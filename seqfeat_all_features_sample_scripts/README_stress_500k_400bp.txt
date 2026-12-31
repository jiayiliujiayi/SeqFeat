SeqFeat 500,000 x 400-bp single-mode Slurm stress test

1) Generate input
   python 06.make_stress_fasta.py

2) Verify
   grep -c '^>' stress_inputs/stress_500k_400bp.fa
   awk 'NR==2{print length($0); exit}' stress_inputs/stress_500k_400bp.fa
   ls -lh stress_inputs/stress_500k_400bp.fa
   df -h .

3) Submit
   bash 07.submit_single_stress_500k_400bp_slurm.sh

4) Monitor
   squeue -u "$USER" -o "%.15i %.45j %.12P %.10T %.10M %.10l %.6D %.25R" | grep -E 'stress_500k_400bp|seqfeat'

5) Check after completion
   OUTDIR=seqfeat_out_stress_500k_400bp PREFIX=stress_500k_400bp EXPECTED_SEQS=500000 bash 08.check_single_stress_500k_400bp.sh

Expected chunk counts with this profile:
  polyrun 1
  gc 1
  kmer 5
  dnashape 10
  deepbind 500
  fimo 100
  deepsea 50

This is intentionally single mode. Run paired 500k only after this succeeds.
