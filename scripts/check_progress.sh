#!/bin/bash
# Check progress of human validation analysis
BASEDIR="/path/to/project/results/validation"

echo "=== Human Validation Progress ($(date)) ==="
echo ""
printf "%-6s %-12s %-20s %-20s\n" "Sample" "Platform" "Assembly" "geNomad"
printf "%s\n" "------------------------------------------------------------"

for s in H1 H2 H3; do
    for p in illumina ont; do
        f="${BASEDIR}/human/assemblies/${s}_${p}/contigs.fa"
        g="${BASEDIR}/human/assemblies/${s}_${p}/genomad/contigs_summary/contigs_plasmid_summary.tsv"

        asm="pending"
        [ -f "$f" ] && asm="DONE ($(du -h $f | cut -f1))"

        gn="pending"
        [ -f "$g" ] && gn="DONE ($(wc -l < $g) contigs)"

        printf "%-6s %-12s %-20s %-20s\n" "$s" "$p" "$asm" "$gn"
    done
done

echo ""
echo "=== Latest log entries ==="
for s in H1 H2 H3; do
    echo "  ${s}: $(tail -1 ${BASEDIR}/human/${s}.log 2>/dev/null || echo 'no log')"
done

echo ""
echo "=== Process status ==="
pgrep -a -f "flye|megahit|genomad" | grep -v grep | grep -v check_progress | head -6 || echo "  No assembly/genomad processes running"
