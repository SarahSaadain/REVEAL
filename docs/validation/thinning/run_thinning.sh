#!/usr/bin/env bash
# Thinning tests: all reads thinned (runs/) and only SCG reads thinned (scgruns/).
# Usage: run_thinning.sh <workdir> <coverage.so[.gz]>...   (raw .so files from REVEAL bam2so)
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd); reveal="$here/../../../src/reveal.py"
work=$1; shift; mkdir -p "$work/runs" "$work/scgruns"; cd "$work"
for f in "$@"; do
  s=$(basename "$f"); s=${s%%_coverage*}; s=${s%%.so*}
  for p in 1 0.5 0.2 0.1 0.05 0.02 0.01; do
    for mode in all scg; do
      if [ $mode = all ]; then dir=runs; windows="250"; else dir=scgruns; windows="0 250"; fi
      [ $mode = all ] && [ $p = 0.01 ] && continue
      o=$dir/${s}_f$p; src=$f
      if [ $p != 1 ]; then python "$here/thin.py" "$f" $o.so $p 7 $([ $mode = scg ] && echo scg); src=$o.so; fi
      for w in $windows; do
        tag=$([ $mode = scg ] && echo ".w$w" || echo "")
        python "$reveal" normalize --so "$src" --outfile $o$tag.norm.so --window $w >/dev/null 2>$o$tag.log || continue
        python "$reveal" covstats --so $o$tag.norm.so --sample-id ${s}_f$p --window $w \
          --norm-report $o$tag.norm.so.report.tsv -o $o$tag.covstats.tsv 2>>$o$tag.log
        rm -f $o$tag.norm.so
      done
      rm -f $o.so
    done
  done
done
python "$here/plot_thinning.py" . "$here/../../img/validation"
