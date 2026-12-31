"""Regression tests for feature-scoped asset resolution (no external tools)."""
import json
import hashlib
import subprocess
import unittest
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import pandas as pd
from seqfeat import pipeline
from seqfeat.features.registry import resolve_feature_names, ALL_FEATURES
from seqfeat.features.dnashape import DnaShapeFeature
from seqfeat.features.deepsea import DeepSeaFeature
from seqfeat.model_types import Config
from seqfeat.validate import validate_config
from seqfeat.slurm_failures import diagnose_failure


class TestFeatureAssetScope(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.fa = self.root / "input.fa"
        self.fa.write_text(">a\nACGTACGT\n>b\nCCCCAAAA\n")
        self.db = self.root / "motifs.meme"
        self.db.write_text("MEME version 5\nMOTIF M1 ALT1\nMOTIF M2 ALT2\n")
        self.deepbind_root = self.root / "deepbind_bundle"
        self.deepbind_params = self.deepbind_root / "db" / "params"
        self.deepbind_params.mkdir(parents=True)

        self.deepbind_models = ["D00001.001", "D00002.001"]

        for mid in self.deepbind_models:
            (self.deepbind_params / f"{mid}.txt").write_text("test")

        self.deepbind_exe = self.deepbind_root / "deepbind"
        self.deepbind_exe.write_text("#!/bin/sh\nexit 0\n")
        self.deepbind_exe.chmod(0o755)

        self.deepbind_ids = self.deepbind_root / "models.ids"
        self.deepbind_ids.write_text(
            "\n".join(self.deepbind_models) + "\n"
        )

        self.deepbind_descriptor = {
            "root": str(self.deepbind_root),
            "exe": str(self.deepbind_exe),
            "ids_file": str(self.deepbind_ids),
            "model_ids": self.deepbind_models,
            "ids_sha256": hashlib.sha256(
                self.deepbind_ids.read_bytes()
            ).hexdigest(),
        }

        self.cfg = Config(
            mode="single", genome=None, input1=self.fa, input2=None,
            features=["gc"], outdir=self.root / "out", prefix="demo",
            dryrun=False, dummy=False, dummy_format="fasta", dummy_n=2,
            dummy_len=8, dummy_seed=1, dummy_outdir=self.root / "dummy",
            dummy_paired=False, keep_dummy=False, sanitize=False,
            threads=1, batch_size=10, strict=True, asset_dir=self.root / "assets",
            no_auto_download=True, seed=1, log_level="INFO",
            log_file=self.root / "out/progress.log", flank=5, indel_policy="skip",
            chunk_size=2, executor="serial", slurm_max_jobs=3, slurm_poll_every=1,
            resume=False, motif_db=["INVALID"],
        )

    def plan(self, cfg):
        return json.loads((Path(cfg.outdir) / f"{cfg.prefix}.run_plan.json").read_text())

    def child(self, feature):
        cfg = replace(self.cfg, features=["gc", "fimo", "dnashape", "deepsea"],
                      motif_db=["CIS_BP"])
        out = self.root / feature
        out.mkdir()
        p = pipeline._write_slurm_child_config(
            config=cfg, cid=0, feat_name=feature, task_outdir=out, task_prefix=feature,
            chunk_fasta1=self.fa, chunk_fasta2=None, dnashape_eligible=True,
            motif_db_paths=[self.db] if feature == "fimo" else None,
            deepbind_assets=(
                self.deepbind_descriptor
                if feature == "deepbind" else None
            ))
        raw = json.loads(p.read_text())
        child_cfg = Config(**{k: v for k, v in raw.items() if not k.startswith("_slurm_child")})
        for name in ("input1", "input2", "outdir", "dummy_outdir", "asset_dir", "log_file"):
            value = getattr(child_cfg, name)
            if value is not None:
                child_cfg = replace(child_cfg, **{name: Path(value)})
        return child_cfg, raw

    def fake_fimo(self, cmd, **kwargs):
        path = Path(cmd[cmd.index("--oc") + 1]) / "fimo.tsv"
        seqid = Path(cmd[-1]).read_text().splitlines()[0][1:]
        path.write_text("motif_id\tmotif_alt_id\tsequence_name\tstart\tstop\tstrand\tscore\tp-value\tq-value\tmatched_sequence\n"
                        f"M1\tALT1\t{seqid}\t1\t4\t+\t5\t0.001\t0.01\tACGT\n")

    def fake_deepbind(self, cmd, **kwargs):
        if "--dump-info" in cmd:
            return subprocess.CompletedProcess(cmd, 0, b"", b"")

        seq_ids = [
            line for line in kwargs["input"].decode().splitlines()
            if line.startswith(">")
        ]

        output = " ".join(self.deepbind_models) + "\n"
        output += "1.25 2.50\n" * len(seq_ids)

        return subprocess.CompletedProcess(
            cmd, 0, output.encode(), b""
        )

    def test_non_deepbind_children_exclude_descriptor(self):
        for feature in ("gc", "dnashape", "deepsea", "fimo"):
            with self.subTest(feature=feature):
                _, raw = self.child(feature)
                self.assertNotIn(
                    "_slurm_child_deepbind_assets", raw
                )

    def test_non_deepbind_pipeline_does_not_resolve_assets(self):
        with patch(
            "seqfeat.pipeline.resolve_deepbind_assets",
            side_effect=AssertionError("DeepBind asset access"),
        ):
            self.assertEqual(pipeline.run_pipeline(self.cfg), 0)

        info = self.plan(self.cfg)["asset_initialization"]
        self.assertEqual(info["deepbind_resolution"], "not_required")
        self.assertIsNone(info["deepbind_assets"])

    def test_deepbind_child_uses_parent_descriptor(self):
        cfg, raw = self.child("deepbind")

        self.assertEqual(
            raw["_slurm_child_deepbind_assets"],
            self.deepbind_descriptor,
        )

        with patch(
            "seqfeat.pipeline.resolve_deepbind_assets",
            side_effect=AssertionError("parent resolver called"),
        ), patch(
            "seqfeat.features.deepbind.resolve_deepbind_assets",
            side_effect=AssertionError("feature resolver called"),
        ), patch(
            "seqfeat.features.deepbind.subprocess.run",
            side_effect=self.fake_deepbind,
        ):
            self.assertEqual(
                pipeline.run_pipeline(cfg, _slurm_child_payload=raw),
                0,
            )

        info = self.plan(cfg)["asset_initialization"]
        self.assertEqual(info["deepbind_resolution"], "parent_resolved")

        frame = pd.read_csv(
            cfg.outdir / "deepbind.features.tsv", sep="\t"
        )

        self.assertEqual(
            list(frame.columns),
            ["seq_id"] + [
                f"deepbind.{mid}" for mid in self.deepbind_models
            ],
        )

    def test_deepbind_child_without_descriptor_fails(self):
        cfg, raw = self.child("deepbind")
        raw.pop("_slurm_child_deepbind_assets")

        with self.assertRaisesRegex(
            RuntimeError, "requires parent-resolved assets"
        ):
            pipeline.run_pipeline(cfg, _slurm_child_payload=raw)

    def test_deepbind_child_rejects_changed_ids(self):
        cfg, raw = self.child("deepbind")
        self.deepbind_ids.write_text("D00001.001\n")

        with self.assertRaisesRegex(
            RuntimeError, "fingerprint mismatch"
        ):
            pipeline.run_pipeline(cfg, _slurm_child_payload=raw)

    def test_deepbind_child_rejects_missing_parameter(self):
        cfg, raw = self.child("deepbind")

        (
            self.deepbind_params /
            f"{self.deepbind_models[0]}.txt"
        ).unlink()

        with self.assertRaisesRegex(
            RuntimeError, "parameter missing/inaccessible"
        ):
            pipeline.run_pipeline(cfg, _slurm_child_payload=raw)

    def check_deepbind_output_schema(self, output_models, valid):
        cfg, raw = self.child("deepbind")

        def fake_output(cmd, **kwargs):
            if "--dump-info" in cmd:
                return subprocess.CompletedProcess(
                    cmd, 0, b"", b""
                )

            n_rows = sum(
                line.startswith(">")
                for line in kwargs["input"].decode().splitlines()
            )

            output = " ".join(output_models) + "\n"
            output += (
                " ".join(["1.25"] * len(output_models)) + "\n"
            ) * n_rows

            return subprocess.CompletedProcess(
                cmd, 0, output.encode(), b""
            )

        with patch(
            "seqfeat.features.deepbind.resolve_deepbind_assets",
            side_effect=AssertionError("feature resolver called"),
        ), patch(
            "seqfeat.features.deepbind.subprocess.run",
            side_effect=fake_output,
        ):
            if valid:
                self.assertEqual(
                    pipeline.run_pipeline(
                        cfg, _slurm_child_payload=raw
                    ),
                    0,
                )
            else:
                with self.assertRaisesRegex(
                    RuntimeError,
                    "DeepBind output model schema mismatch",
                ):
                    pipeline.run_pipeline(
                        cfg, _slurm_child_payload=raw
                    )

    def test_deepbind_output_missing_model(self):
        self.check_deepbind_output_schema(
            self.deepbind_models[:1], valid=False
        )

    def test_deepbind_output_reordered_models(self):
        self.check_deepbind_output_schema(
            self.deepbind_models[::-1], valid=False
        )

    def test_deepbind_output_unexpected_model(self):
        self.check_deepbind_output_schema(
            self.deepbind_models + ["D99999.001"],
            valid=False,
        )

    def test_deepbind_output_substituted_model(self):
        self.check_deepbind_output_schema(
            [self.deepbind_models[0], "D99999.001"],
            valid=False,
        )

    def test_deepbind_output_exact_schema(self):
        self.check_deepbind_output_schema(
            self.deepbind_models, valid=True
        )

    def test_deepbind_parent_resolves_once(self):
        cfg = replace(
            self.cfg,
            features=["deepbind"],
            chunk_size=1,
        )

        with patch(
            "seqfeat.pipeline.resolve_deepbind_assets",
            return_value=self.deepbind_descriptor,
        ) as resolver, patch(
            "seqfeat.features.deepbind.resolve_deepbind_assets",
            side_effect=AssertionError("feature resolver called"),
        ), patch(
            "seqfeat.features.deepbind.subprocess.run",
            side_effect=self.fake_deepbind,
        ):
            self.assertEqual(pipeline.run_pipeline(cfg), 0)

        resolver.assert_called_once()

        info = self.plan(cfg)["asset_initialization"]
        self.assertEqual(info["deepbind_resolution"], "resolved_here")
        self.assertEqual(
            info["deepbind_assets"], self.deepbind_descriptor
        )

    def run_deepbind_resume_fixture(self, cfg, corrupt_output=False):
        """Run the real pipeline with synthetic DeepBind scoring."""
        score_calls = []

        def fake_score(cmd, **kwargs):
            if "--dump-info" not in cmd:
                score_calls.append(list(cmd))

            return self.fake_deepbind(cmd, **kwargs)

        original_runner = pipeline._run_features_on_fasta

        def corrupt_runner(*args, **kwargs):
            frame, metadata = original_runner(*args, **kwargs)

            if kwargs.get("feature_names") == ["deepbind"]:
                columns = list(frame.columns)
                columns[-1] = "deepbind.D99999.001"
                frame.columns = columns

            return frame, metadata

        with patch(
            "seqfeat.pipeline.resolve_deepbind_assets",
            return_value=self.deepbind_descriptor,
        ), patch(
            "seqfeat.features.deepbind.resolve_deepbind_assets",
            side_effect=AssertionError("feature resolver called"),
        ), patch(
            "seqfeat.features.deepbind.subprocess.run",
            side_effect=fake_score,
        ):
            if corrupt_output:
                with patch(
                    "seqfeat.pipeline._run_features_on_fasta",
                    side_effect=corrupt_runner,
                ):
                    pipeline.run_pipeline(cfg)
            else:
                self.assertEqual(pipeline.run_pipeline(cfg), 0)

        return len(score_calls)

    def deepbind_resume_config(self, mode="single"):
        return replace(
            self.cfg,
            features=["deepbind"],
            chunk_size=2,
            executor="serial",
            mode=mode,
            input2=self.fa if mode == "paired" else None,
            resume=False,
        )

    def deepbind_chunk_table(self, cfg):
        files = sorted(
            Path(cfg.outdir).glob(
                ".out/chunks/*/deepbind/chunk_*/*.features.tsv"
            )
        )

        self.assertEqual(len(files), 1, files)
        return files[0]

    def check_deepbind_resume(self, mode, corruption=None):
        cfg = self.deepbind_resume_config(mode)

        # First execution creates a valid feature chunk.
        initial_calls = self.run_deepbind_resume_fixture(cfg)
        expected_calls = 2 if mode == "paired" else 1
        self.assertEqual(initial_calls, expected_calls)

        table = self.deepbind_chunk_table(cfg)

        original_bytes = table.read_bytes()

        done = (table.parent / 'DONE')

        self.assertTrue(done.is_file())

        status = table.with_name(
            table.name.removesuffix(".features.tsv")
            + ".STATUS.json"
        )

        self.assertTrue(status.is_file())

        if corruption == "missing_done":
            done.unlink()

        elif corruption is not None:
            frame = pd.read_csv(table, sep="\t")
            columns = list(frame.columns)

            if corruption == "missing_model":
                frame = frame.drop(columns=[columns[-1]])

            elif corruption == "substituted_model":
                frame = frame.rename(
                    columns={
                        columns[-1]: "deepbind.D99999.001"
                    }
                )

            elif corruption == "reordered_models":
                columns[1], columns[2] = (
                    columns[2], columns[1]
                )
                frame = frame[columns]

            else:
                self.fail(f"Unknown corruption: {corruption}")

            frame.to_csv(table, sep="\t", index=False)

            # Make STATUS metadata agree with the corrupted
            # table, so width validation alone cannot reject it.
            metadata = json.loads(status.read_text())
            metadata["n_cols"] = len(frame.columns)
            metadata["n_rows"] = len(frame)
            status.write_text(json.dumps(metadata))

            self.assertTrue(done.is_file())

        # Resume must independently validate the model schema.
        resumed_calls = self.run_deepbind_resume_fixture(
            replace(cfg, resume=True)
        )

        if corruption in (None, "missing_done"):
            self.assertEqual(
                resumed_calls, 0,
                "Valid chunk was unnecessarily recomputed",
            )
        else:
            self.assertEqual(
                resumed_calls, expected_calls,
                "Corrupted chunk was incorrectly reused",
            )

        self.assertTrue(done.is_file())
        self.assertEqual(table.read_bytes(), original_bytes)

        final = pd.read_csv(
            cfg.outdir / f"{cfg.prefix}.features.tsv",
            sep="\t",
        )

        expected_header = pipeline._expected_deepbind_chunk_header(
            self.deepbind_descriptor, mode
        )

        self.assertEqual(list(final.columns), expected_header)

    def test_deepbind_resume_valid_single(self):
        self.check_deepbind_resume("single")

    def test_deepbind_resume_valid_paired(self):
        self.check_deepbind_resume("paired")

    def test_deepbind_resume_recreates_missing_done(self):
        self.check_deepbind_resume(
            "single", "missing_done"
        )

    def test_deepbind_resume_rejects_missing_model(self):
        self.check_deepbind_resume(
            "single", "missing_model"
        )

    def test_deepbind_resume_rejects_substituted_model(self):
        self.check_deepbind_resume(
            "single", "substituted_model"
        )

    def test_deepbind_resume_rejects_reordered_models(self):
        self.check_deepbind_resume(
            "single", "reordered_models"
        )

    def test_deepbind_paired_resume_rejects_corruption(self):
        self.check_deepbind_resume(
            "paired", "substituted_model"
        )

    def test_deepbind_invalid_local_output_has_no_done(self):
        cfg = self.deepbind_resume_config("single")

        with self.assertRaisesRegex(
            RuntimeError,
            "Local chunk output validation failed",
        ):
            self.run_deepbind_resume_fixture(
                cfg, corrupt_output=True
            )

        table = self.deepbind_chunk_table(cfg)

        done = (table.parent / 'DONE')

        self.assertFalse(
            done.exists(),
            "Invalid output must never receive a DONE marker",
        )

        self.assertFalse(
            (cfg.outdir / f"{cfg.prefix}.features.tsv").exists()
        )

    def test_deepbind_child_rejects_corrupted_table(self):
        """Child must reject corruption after native scoring."""
        cfg, raw = self.child("deepbind")

        original_runner = pipeline._run_features_on_fasta

        def corrupt_runner(*args, **kwargs):
            frame, metadata = original_runner(*args, **kwargs)

            columns = list(frame.columns)
            columns[-1] = "deepbind.D99999.001"
            frame.columns = columns

            return frame, metadata

        with patch(
            "seqfeat.pipeline.resolve_deepbind_assets",
            side_effect=AssertionError("parent resolver called"),
        ), patch(
            "seqfeat.features.deepbind.resolve_deepbind_assets",
            side_effect=AssertionError("feature resolver called"),
        ), patch(
            "seqfeat.features.deepbind.subprocess.run",
            side_effect=self.fake_deepbind,
        ), patch(
            "seqfeat.pipeline._run_features_on_fasta",
            side_effect=corrupt_runner,
        ):
            with self.assertRaisesRegex(
                RuntimeError,
                "Slurm child DeepBind output validation failed",
            ):
                pipeline.run_pipeline(
                    cfg, _slurm_child_payload=raw
                )

        self.assertTrue(
            (cfg.outdir / "deepbind.features.tsv").is_file()
        )

    def check_deepbind_final_integration_corruption(self, mode):
        """Corrupt accepted chunks immediately before finalization."""
        cfg = replace(
            self.deepbind_resume_config(mode),
            chunk_size=1,
        )

        original_status = pipeline._append_chunk_status
        corrupted = []

        def corrupt_after_done(status_path, record):
            result = original_status(status_path, record)

            if (
                record.get("feature") == "deepbind"
                and record.get("event") == "DONE"
                and record.get("state") == "COMPLETED"
            ):
                chunk = str(record["chunk"])

                matches = sorted(
                    Path(cfg.outdir).glob(
                        ".out/chunks/*/deepbind/"
                        f"chunk_{chunk}/*.features.tsv"
                    )
                )

                self.assertEqual(len(matches), 1, matches)

                table = matches[0]

                self.assertTrue(
                    (table.parent / "DONE").is_file()
                )

                frame = pd.read_csv(table, sep="\t")
                original_width = len(frame.columns)

                frame = frame.rename(
                    columns={
                        frame.columns[-1]: "deepbind.D99999.001"
                    }
                )

                self.assertEqual(
                    len(frame.columns), original_width
                )

                frame.to_csv(table, sep="\t", index=False)
                corrupted.append(table)

            return result

        with patch(
            "seqfeat.pipeline.resolve_deepbind_assets",
            return_value=self.deepbind_descriptor,
        ), patch(
            "seqfeat.features.deepbind.resolve_deepbind_assets",
            side_effect=AssertionError("feature resolver called"),
        ), patch(
            "seqfeat.features.deepbind.subprocess.run",
            side_effect=self.fake_deepbind,
        ), patch(
            "seqfeat.pipeline._append_chunk_status",
            side_effect=corrupt_after_done,
        ):
            with self.assertRaisesRegex(
                RuntimeError,
                "Feature chunk validation failed before streaming merge",
            ):
                pipeline.run_pipeline(cfg)

        # Both chunks have identical corrupted schemas.
        self.assertEqual(len(corrupted), 2)

        headers = [
            list(pd.read_csv(path, sep="\t", nrows=0).columns)
            for path in corrupted
        ]

        self.assertEqual(headers[0], headers[1])

        self.assertFalse(
            (cfg.outdir / f"{cfg.prefix}.features.tsv").exists()
        )

        self.assertFalse(
            (cfg.outdir / f"{cfg.prefix}.features.diff.tsv").exists()
        )

    def test_deepbind_final_integration_rejects_corruption_single(self):
        self.check_deepbind_final_integration_corruption("single")

    def test_deepbind_final_integration_rejects_corruption_paired(self):
        self.check_deepbind_final_integration_corruption("paired")

    def check_merge_only(
        self,
        mode="single",
        executor="serial",
        corruption=None,
    ):
        cfg = self.deepbind_resume_config(mode)

        # Generate valid chunks using normal execution.
        self.run_deepbind_resume_fixture(cfg)

        table = self.deepbind_chunk_table(cfg)
        original_chunk = table.read_bytes()

        done = table.parent / "DONE"
        self.assertTrue(done.is_file())

        final = cfg.outdir / f"{cfg.prefix}.features.tsv"
        diff = cfg.outdir / f"{cfg.prefix}.features.diff.tsv"

        original_final = final.read_bytes()
        original_diff = (
            diff.read_bytes() if diff.exists() else None
        )

        # Remove final matrices so merge-only must recreate them.
        final.unlink()
        diff.unlink(missing_ok=True)

        if corruption == "missing_chunk":
            table.unlink()

        elif corruption == "missing_done":
            done.unlink()

        elif corruption == "substituted_model":
            frame = pd.read_csv(table, sep="\t")

            frame = frame.rename(
                columns={
                    frame.columns[-1]: "deepbind.D99999.001"
                }
            )

            frame.to_csv(table, sep="\t", index=False)

        merge_cfg = replace(
            cfg,
            merge_only=True,
            executor=executor,
            resume=False,
        )

        with patch(
            "seqfeat.pipeline.resolve_deepbind_assets",
            return_value=self.deepbind_descriptor,
        ), patch(
            "seqfeat.features.deepbind.resolve_deepbind_assets",
            side_effect=AssertionError("feature resolver called"),
        ), patch(
            "seqfeat.features.deepbind.subprocess.run",
            side_effect=self.fake_deepbind,
        ), patch(
            "seqfeat.pipeline._run_features_on_fasta",
            side_effect=AssertionError(
                "Merge-only attempted feature computation"
            ),
        ) as compute, patch(
            "seqfeat.pipeline._submit_sbatch",
            side_effect=AssertionError(
                "Merge-only attempted Slurm submission"
            ),
        ) as submit:

            if corruption in (
                "missing_chunk", "substituted_model"
            ):
                with self.assertRaisesRegex(
                    RuntimeError,
                    "Feature chunk validation failed before streaming merge",
                ):
                    pipeline.run_pipeline(merge_cfg)

                self.assertFalse(final.exists())
                self.assertFalse(diff.exists())

            else:
                self.assertEqual(
                    pipeline.run_pipeline(merge_cfg), 0
                )

                self.assertEqual(
                    final.read_bytes(), original_final
                )

                self.assertEqual(
                    table.read_bytes(), original_chunk
                )

                if mode == "paired":
                    self.assertIsNotNone(original_diff)

                    self.assertEqual(
                        diff.read_bytes(), original_diff
                    )

            compute.assert_not_called()
            submit.assert_not_called()

        if corruption == "missing_done":
            self.assertFalse(done.exists())

        elif corruption == "missing_chunk":
            self.assertFalse(table.exists())

        elif corruption == "substituted_model":
            self.assertNotEqual(
                table.read_bytes(), original_chunk
            )

    def test_merge_only_valid_single(self):
        self.check_merge_only("single")

    def test_merge_only_valid_paired(self):
        self.check_merge_only("paired")

    def test_merge_only_local_executor(self):
        self.check_merge_only(
            "single", executor="local"
        )

    def test_merge_only_missing_done(self):
        self.check_merge_only(
            "single", corruption="missing_done"
        )

    def test_merge_only_missing_chunk_fails(self):
        self.check_merge_only(
            "single", corruption="missing_chunk"
        )

    def test_merge_only_corrupted_schema_fails(self):
        self.check_merge_only(
            "single", corruption="substituted_model"
        )

    def test_merge_only_rejects_chunk_id(self):
        cfg = replace(
            self.deepbind_resume_config("single"),
            merge_only=True,
            chunk_id=0,
        )

        with patch(
            "seqfeat.pipeline.resolve_deepbind_assets",
            return_value=self.deepbind_descriptor,
        ), patch(
            "seqfeat.features.deepbind.subprocess.run",
            side_effect=self.fake_deepbind,
        ), patch(
            "seqfeat.pipeline._run_features_on_fasta",
            side_effect=AssertionError(
                "Unexpected feature computation"
            ),
        ):
            with self.assertRaisesRegex(
                RuntimeError,
                "--merge-only cannot be combined with --chunk-id",
            ):
                pipeline.run_pipeline(cfg)

    def test_nonstrict_deepbind_asset_failure(self):
        cfg = replace(
            self.cfg,
            features=["gc", "deepbind"],
            strict=False,
        )

        with patch(
            "seqfeat.pipeline.resolve_deepbind_assets",
            side_effect=RuntimeError("Injected asset failure"),
        ) as resolver, patch(
            "seqfeat.features.deepbind.resolve_deepbind_assets",
            side_effect=AssertionError("Unexpected asset retry"),
        ), patch(
            "seqfeat.features.deepbind.subprocess.run",
            side_effect=AssertionError("Unexpected DeepBind scoring"),
        ):
            self.assertEqual(pipeline.run_pipeline(cfg), 0)

        resolver.assert_called_once()

        frame = pd.read_csv(
            cfg.outdir / f"{cfg.prefix}.features.tsv",
            sep="\t",
        )

        self.assertEqual(len(frame), 2)
        self.assertGreater(len(frame.columns), 1)
        self.assertFalse(
            any(c.startswith("deepbind.") for c in frame.columns)
        )

        plan = self.plan(cfg)

        self.assertEqual(
            plan["asset_initialization"]["deepbind_resolution"],
            "failed",
        )

        self.assertNotIn("deepbind", plan["feature_chunks"])
        self.assertIn("gc", plan["feature_chunks"])

    def test_strict_deepbind_asset_failure(self):
        cfg = replace(
            self.cfg,
            features=["gc", "deepbind"],
            strict=True,
        )

        with patch(
            "seqfeat.pipeline.resolve_deepbind_assets",
            side_effect=RuntimeError("Injected asset failure"),
        ):
            with self.assertRaisesRegex(
                RuntimeError, "Injected asset failure"
            ):
                pipeline.run_pipeline(cfg)

        self.assertFalse(
            (cfg.outdir / f"{cfg.prefix}.features.tsv").exists()
        )

    def test_nonstrict_all_features_unavailable(self):
        cfg = replace(
            self.cfg,
            features=["deepbind"],
            strict=False,
        )

        with patch(
            "seqfeat.pipeline.resolve_deepbind_assets",
            side_effect=RuntimeError("Injected asset failure"),
        ):
            self.assertNotEqual(pipeline.run_pipeline(cfg), 0)

        self.assertFalse(
            (cfg.outdir / f"{cfg.prefix}.features.tsv").exists()
        )

    def test_nonstrict_excludes_stale_deepbind_chunks(self):
        cfg = replace(
            self.deepbind_resume_config("single"),
            features=["gc", "deepbind"],
        )

        self.run_deepbind_resume_fixture(cfg)

        table = self.deepbind_chunk_table(cfg)
        original_chunk = table.read_bytes()

        self.assertTrue((table.parent / "DONE").exists())

        cfg = replace(
            cfg,
            strict=False,
            resume=True,
        )

        with patch(
            "seqfeat.pipeline.resolve_deepbind_assets",
            side_effect=RuntimeError("Injected asset failure"),
        ), patch(
            "seqfeat.features.deepbind.subprocess.run",
            side_effect=AssertionError("Unexpected DeepBind scoring"),
        ):
            self.assertEqual(pipeline.run_pipeline(cfg), 0)

        frame = pd.read_csv(
            cfg.outdir / f"{cfg.prefix}.features.tsv",
            sep="\t",
        )

        self.assertFalse(
            any(c.startswith("deepbind.") for c in frame.columns)
        )

        self.assertNotIn(
            "deepbind", self.plan(cfg)["feature_chunks"]
        )

        # Historical chunks must not be destroyed.
        self.assertEqual(table.read_bytes(), original_chunk)

    def test_nonstrict_child_missing_descriptor_fails(self):
        cfg, raw = self.child("deepbind")
        cfg = replace(cfg, strict=False)

        raw.pop("_slurm_child_deepbind_assets")

        with self.assertRaisesRegex(
            RuntimeError, "requires parent-resolved assets"
        ):
            pipeline.run_pipeline(
                cfg, _slurm_child_payload=raw
            )

    def test_nonstrict_merge_only_asset_failure(self):
        cfg = replace(
            self.deepbind_resume_config("single"),
            strict=False,
            merge_only=True,
        )

        with patch(
            "seqfeat.pipeline.resolve_deepbind_assets",
            side_effect=RuntimeError("Injected asset failure"),
        ):
            with self.assertRaisesRegex(
                RuntimeError, "Injected asset failure"
            ):
                pipeline.run_pipeline(cfg)

    def test_nonstrict_other_dependency_failure(self):
        cfg = replace(
            self.cfg,
            features=["gc", "dnashape"],
            strict=False,
        )

        with patch.object(
            DnaShapeFeature,
            "check_deps",
            side_effect=RuntimeError("Injected dependency failure"),
        ), patch.object(
            DnaShapeFeature,
            "compute",
            side_effect=AssertionError("Unavailable feature computed"),
        ) as compute:
            self.assertEqual(pipeline.run_pipeline(cfg), 0)

        compute.assert_not_called()

        plan = self.plan(cfg)

        self.assertNotIn("dnashape", plan["feature_chunks"])
        self.assertIn("gc", plan["feature_chunks"])

        frame = pd.read_csv(
            cfg.outdir / f"{cfg.prefix}.features.tsv",
            sep="\t",
        )

        self.assertEqual(len(frame), 2)
        self.assertGreater(len(frame.columns), 1)

    def test_strict_other_dependency_failure(self):
        cfg = replace(
            self.cfg,
            features=["gc", "dnashape"],
            strict=True,
        )

        with patch.object(
            DnaShapeFeature,
            "check_deps",
            side_effect=RuntimeError("Injected dependency failure"),
        ), patch.object(
            DnaShapeFeature,
            "compute",
            side_effect=AssertionError("Unavailable feature computed"),
        ) as compute:
            self.assertNotEqual(pipeline.run_pipeline(cfg), 0)

        compute.assert_not_called()

        self.assertFalse(
            (cfg.outdir / f"{cfg.prefix}.features.tsv").exists()
        )

    def test_registry_expands_all_and_csv(self):
        self.assertEqual(resolve_feature_names(["gc,all", "GC"]), ["gc"] + [x for x in ALL_FEATURES if x != "gc"])

    def test_all_requires_motif_db(self):
        with self.assertRaisesRegex(RuntimeError, "requires --motif-db"):
            validate_config(replace(self.cfg, features=["all"], motif_db=None))

    def test_non_fimo_ignores_invalid_motif_option(self):
        with patch("seqfeat.pipeline.ensure_motif_db_multi", side_effect=AssertionError("motif access")):
            self.assertEqual(pipeline.run_pipeline(self.cfg), 0)
        plan = self.plan(self.cfg)
        self.assertIsNone(plan["motif_db_resolved_paths"])
        self.assertFalse(plan["asset_initialization"]["motif_db_required"])
        self.assertEqual(plan["asset_initialization"]["motif_db_requested"], ["INVALID"])

    def test_non_fimo_children_drop_motif_config(self):
        for feature in ("gc", "dnashape", "deepsea", "deepbind"):
            with self.subTest(feature=feature):
                _, raw = self.child(feature)
                self.assertIsNone(raw["motif_db"])
                self.assertNotIn("_slurm_child_motif_db_paths", raw)

    def test_dnashape_and_sei_contexts_do_not_receive_motifs(self):
        def check(ctx):
            self.assertNotIn("motif_db_paths", ctx.extra)
        def compute(ctx):
            check(ctx)
            return pd.DataFrame({"seq_id": ["a", "b"], "mock": [2, 3]})
        from types import SimpleNamespace

        assets = SimpleNamespace(
            model_py=self.root / "sei.py",
            weights=self.root / "sei_weights.pth",
            targets=self.root / "sei_targets.txt",
        )

        assets.model_py.write_text("# Mock Sei model")
        assets.weights.write_bytes(b"mock weights")
        assets.targets.write_text("mock_target")

        cfg = replace(self.cfg, features=["gc", "dnashape", "deepsea"], deepsea_backend="sei_local")
        with patch("seqfeat.features.sei_local.resolve_sei_assets", return_value=assets), \
             patch("seqfeat.pipeline.ensure_motif_db_multi", side_effect=AssertionError("motif access")), \
             patch.object(DnaShapeFeature, "check_deps", side_effect=check), \
             patch.object(DeepSeaFeature, "check_deps", side_effect=check), \
             patch.object(DnaShapeFeature, "compute", side_effect=compute), \
             patch.object(DeepSeaFeature, "compute", side_effect=compute):
            self.assertEqual(pipeline.run_pipeline(cfg), 0)

    def test_fimo_child_inherits_paths_without_resolving_or_parsing(self):
        cfg, raw = self.child("fimo")
        self.assertEqual(raw["_slurm_child_motif_db_paths"], [str(self.db)])
        with patch("seqfeat.pipeline.ensure_motif_db_multi", side_effect=AssertionError("resolver called")), \
             patch("seqfeat.features.fimo.ensure_motif_db_multi", side_effect=AssertionError("fallback called")), \
             patch("seqfeat.pipeline._parse_meme_motifs_for_schema", side_effect=AssertionError("schema parsed")), \
             patch("seqfeat.features.fimo.shutil.which", return_value="/fake/fimo"), \
             patch("seqfeat.features.fimo.subprocess.run", side_effect=self.fake_fimo):
            self.assertEqual(pipeline.run_pipeline(cfg, _slurm_child_payload=raw), 0)
        info = self.plan(cfg)["asset_initialization"]
        self.assertEqual(info["motif_db_resolution"], "parent_resolved")
        self.assertFalse(info["motif_schema_parsed"])
        self.assertTrue((cfg.outdir / "fimo.features.tsv").is_file())

    def test_fimo_child_missing_path_does_not_fallback(self):
        cfg, raw = self.child("fimo")
        self.db.unlink()
        with patch("seqfeat.pipeline.ensure_motif_db_multi", side_effect=AssertionError("resolver called")):
            with self.assertRaisesRegex(RuntimeError, "Resolved motif DB missing/empty"):
                pipeline.run_pipeline(cfg, _slurm_child_payload=raw)

    def test_missing_inherited_asset_requires_parent_corroboration(self):
        err = self.root / "worker.err"
        err.write_text(f"RuntimeError: Resolved motif DB missing/empty: {self.db} (from CIS_BP)\n")
        self.assertEqual(diagnose_failure("FAILED", "1:0", err, shared_roots=[self.root]).classification,
                         "transient_shared_filesystem")
        self.db.unlink()
        self.assertEqual(diagnose_failure("FAILED", "1:0", err, shared_roots=[self.root]).classification,
                         "software_or_runtime_error")

    def test_fimo_parent_fixed_schema_preserves_no_hit_motifs(self):
        cfg = replace(self.cfg, features=["gc", "fimo"], motif_db=["CIS_BP"],
                      mode="paired", input2=self.fa)
        with patch("seqfeat.pipeline.ensure_motif_db_multi", return_value=[self.db]) as resolver, \
             patch("seqfeat.features.fimo.ensure_motif_db_multi", side_effect=AssertionError("fallback called")), \
             patch("seqfeat.features.fimo.shutil.which", return_value="/fake/fimo"), \
             patch("seqfeat.features.fimo.subprocess.run", side_effect=self.fake_fimo):
            self.assertEqual(pipeline.run_pipeline(cfg), 0)
        resolver.assert_called_once()
        frame = pd.read_csv(cfg.outdir / "demo.features.tsv", sep="\t")
        expected = pipeline._expected_fimo_sig_columns_from_motif_dbs(motif_dbs=["CIS_BP"], motif_db_paths=[self.db], mode="paired")
        self.assertTrue(set(expected).issubset(frame.columns))
        nohits = [c for c in expected if "M2" in c]
        self.assertTrue(nohits)
        self.assertTrue((frame[nohits] == 0).all().all())
        self.assertTrue(self.plan(cfg)["asset_initialization"]["motif_schema_parsed"])
        diff = pd.read_csv(cfg.outdir / "demo.features.diff.tsv", sep="\t")
        diff_nohits = diff.filter(regex="M2")
        self.assertGreater(len(diff_nohits.columns), 0)
        self.assertTrue((diff_nohits == 0).all().all())


    def test_fimo_complete_no_hits(self):
        def fake_fimo_no_hits(cmd, **kwargs):
            path = Path(cmd[cmd.index("--oc") + 1]) / "fimo.tsv"
            path.write_text(
                "\n"
                "# FIMO (Find Individual Motif Occurrences): Version 5.5.9\n"
                "# The format of this file is described in the FIMO documentation.\n"
                "# fimo --oc output motif.meme input.fa\n"
            )
            return subprocess.CompletedProcess(cmd, 0)

        for mode in ("single", "paired"):
            with self.subTest(mode=mode):
                cfg = replace(
                    self.cfg,
                    features=["gc", "fimo"],
                    motif_db=["CIS_BP"],
                    mode=mode,
                    input2=self.fa if mode == "paired" else None,
                    outdir=self.root / f"out_no_hits_{mode}",
                    log_file=self.root / f"no_hits_{mode}.log",
                )

                with patch(
                    "seqfeat.pipeline.ensure_motif_db_multi",
                    return_value=[self.db],
                ), patch(
                    "seqfeat.features.fimo.shutil.which",
                    return_value="/fake/fimo",
                ), patch(
                    "seqfeat.features.fimo.subprocess.run",
                    side_effect=fake_fimo_no_hits,
                ):
                    self.assertEqual(pipeline.run_pipeline(cfg), 0)

                frame = pd.read_csv(
                    cfg.outdir / "demo.features.tsv", sep="\t"
                )

                expected = pipeline._expected_fimo_sig_columns_from_motif_dbs(
                    motif_dbs=["CIS_BP"],
                    motif_db_paths=[self.db],
                    mode=mode,
                )

                self.assertEqual(len(frame), 2)
                self.assertTrue(expected)
                self.assertTrue(set(expected).issubset(frame.columns))
                self.assertTrue((frame[expected] == 0).all().all())

                if mode == "paired":
                    diff = pd.read_csv(
                        cfg.outdir / "demo.features.diff.tsv", sep="\t"
                    )
                    sig = diff.filter(regex=r"^fimo_sig\.diff\.(n|score)_")
                    self.assertEqual(len(sig.columns), 4)
                    self.assertEqual(len(diff), 2)
                    self.assertTrue((sig == 0).all().all())



    def check_fimo_parent_cache(self, mutation):
        from seqfeat.fimo_postprocess import (
            process_manifest_chunk,
            validate_manifest_chunk_cache,
        )

        cfg = replace(
            self.cfg,
            features=["gc", "fimo"],
            motif_db=["CIS_BP"],
            mode="single",
        )

        with patch(
            "seqfeat.pipeline.ensure_motif_db_multi",
            return_value=[self.db],
        ), patch(
            "seqfeat.features.fimo.shutil.which",
            return_value="/fake/fimo",
        ), patch(
            "seqfeat.features.fimo.subprocess.run",
            side_effect=self.fake_fimo,
        ):
            self.assertEqual(pipeline.run_pipeline(cfg), 0)

        final = cfg.outdir / "demo.features.tsv"
        original_final = final.read_bytes()

        cdir = (
            cfg.outdir / ".out" / "chunks" / cfg.prefix
            / "fimo" / "chunk_0000"
        )
        self.assertTrue(cdir.is_dir())

        manifest = pipeline._write_fimo_postprocess_manifest(
            config=cfg,
            outdir=cfg.outdir,
            fimo_chunks=[{
                "chunk_id": 0,
                "dir": str(cdir),
                "row_start": 0,
                "row_end": 1,
            }],
            motif_dbs=["CIS_BP"],
            expected_motifs_by_db={
                "CIS_BP": [("M1", "ALT1"), ("M2", "ALT2")]
            },
        )

        result = process_manifest_chunk(manifest, 0)["results"][0]
        self.assertEqual(result["status"], "OK")
        self.assertTrue(validate_manifest_chunk_cache(manifest, 0))

        sig = Path(result["sig_path"])
        original_sig = sig.read_bytes()
        original_mtime = sig.stat().st_mtime_ns

        if mutation == "corrupted_sig":
            sig.write_text("corrupted cache\\n")

        elif mutation == "missing_raw":
            for pattern in ("fimo.input1.tsv", "fimo.tsv", "fimo.txt"):
                for raw in cdir.rglob(pattern):
                    raw.unlink()

        elif mutation in ("zero_byte_raw", "invalid_schema_raw"):
            raw = Path(result["source_path"])

            if mutation == "zero_byte_raw":
                raw.write_bytes(b"")
            else:
                raw.write_text("invalid_column\\ninvalid_value\\n")

        final.unlink()

        merge_cfg = replace(
            cfg,
            merge_only=True,
            resume=False,
        )

        with patch(
            "seqfeat.pipeline.ensure_motif_db_multi",
            return_value=[self.db],
        ), patch(
            "seqfeat.pipeline._run_features_on_fasta",
            side_effect=AssertionError("Unexpected feature computation"),
        ) as compute, patch(
            "seqfeat.pipeline._submit_sbatch",
            side_effect=AssertionError("Unexpected Slurm submission"),
        ) as submit, patch(
            "seqfeat.features.fimo.shutil.which",
            return_value=None,
        ), patch.dict(
            "os.environ",
            {"FIMO_BIN": "/nonexistent/seqfeat-test-fimo"},
        ), patch(
            "seqfeat.fimo_postprocess.validate_manifest_chunk_cache",
            wraps=validate_manifest_chunk_cache,
        ) as validator:

            if mutation in (
                "missing_raw", "zero_byte_raw", "invalid_schema_raw"
            ):
                with self.assertRaisesRegex(
                    RuntimeError,
                    "Missing FIMO computational result|Invalid FIMO|Empty FIMO|Zero-byte FIMO",
                ):
                    pipeline.run_pipeline(merge_cfg)

                self.assertFalse(final.exists())

            else:
                self.assertEqual(pipeline.run_pipeline(merge_cfg), 0)
                self.assertEqual(final.read_bytes(), original_final)
                self.assertEqual(sig.read_bytes(), original_sig)

                if mutation == "none":
                    self.assertEqual(
                        sig.stat().st_mtime_ns,
                        original_mtime,
                    )

            validator.assert_called()
            compute.assert_not_called()
            submit.assert_not_called()

    def test_fimo_parent_cache_valid(self):
        self.check_fimo_parent_cache("none")

    def test_fimo_parent_cache_corrupted(self):
        self.check_fimo_parent_cache("corrupted_sig")

    def test_fimo_parent_cache_missing_raw(self):
        self.check_fimo_parent_cache("missing_raw")


    def test_fimo_parent_cache_zero_byte_raw(self):
        self.check_fimo_parent_cache("zero_byte_raw")

    def test_fimo_parent_cache_invalid_schema_raw(self):
        self.check_fimo_parent_cache("invalid_schema_raw")


if __name__ == "__main__":
    unittest.main()
