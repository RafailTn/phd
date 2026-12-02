#!/usr/bin/env bash
# H1 controls, steps 1-5: rerun the analyses on the tables in results/chimeric_trunc75 and write one
# text table per step there. make_crossbait_report.py section 11 reads these. Needs the mapped 75-nt
# pairs, coverage/ and blocks/coverage/; the BAM counts (context/) are reused when present.
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); root=$(cd "$here/../.." && pwd)
py=$root/deps/.pixi/envs/default/bin/python3; [[ -x $py ]] || py=python3
T=${1:-$root/results/chimeric_trunc75}
run() { "$py" "$here/$1" "${@:3}" > "$T/$2.txt.tmp"; mv "$T/$2.txt.tmp" "$T/$2.txt"; echo "$2"; }
run trunc75_binding.py binding75 "$T/blocks"      # has FBL HepG2 as well
run locus_binding_model.py locus_model
run locus_holdout.py locus_holdout
[[ -s $T/context/window_counts.tsv.gz ]] || "$py" "$here/locus_context_control.py"
run locus_context_report.py context
run stable_rna_yardstick.py stable_rna
run mature_end_test.py mature_ends
run mature_start_enrichment.py mature_start_enrichment
run box_fold_test.py box_fold
run h1_set_tests.py set_tests                  # needs locus_model, context, mature_ends and box_fold
