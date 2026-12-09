#!/usr/bin/env bash
# Progress and health of the running screen.
cd "$(dirname "$0")/.."
TOT=$(wc -l < results/.allpairs 2>/dev/null || echo 33532)
N=$(cat results/shards/*.tsv 2>/dev/null | wc -l)
OK=$(cat results/shards/*.tsv 2>/dev/null | awk -F'\t' '$7=="ok"' | wc -l)
ERR=$(cat results/shards/*.tsv 2>/dev/null | awk -F'\t' '$7=="err"' | wc -l)
T0=$(date -d "$(grep '^started' logs/11_screen.log | sed 's/.*: //')" +%s 2>/dev/null)
NOW=$(date +%s); EL=$(( NOW - T0 ))
printf "done      : %d / %d  (%.1f%%)\n" "$N" "$TOT" "$(echo "100*$N/$TOT"|bc -l)"
printf "ok / err  : %d / %d\n" "$OK" "$ERR"
printf "elapsed   : %dh %02dm\n" $((EL/3600)) $(((EL%3600)/60))
if [ "$N" -gt 50 ]; then
  RATE=$(echo "scale=3; $N/$EL" | bc -l)
  REM=$(echo "scale=0; ($TOT-$N)/$RATE" | bc -l)
  printf "rate      : %s dockings/s\n" "$RATE"
  printf "remaining : %dh %02dm   (ETA %s)\n" $((REM/3600)) $(((REM%3600)/60)) \
         "$(date -d "+$REM seconds" '+%H:%M')"
fi
printf "vina procs: %s\n" "$(pgrep -c vina)"
printf "receptors seen: %s / 332\n" "$(cat results/shards/*.tsv 2>/dev/null | cut -f1 | sort -u | wc -l)"
if [ "$ERR" -gt 0 ]; then
  echo "--- errors ---"
  cat results/shards/*.tsv | awk -F'\t' '$7=="err"{print $8}' | sort | uniq -c | sort -rn | head -5
fi
