#!/bin/bash
echo "=== Checkpoint Download Status ==="
echo ""
for f in rfd3_latest.ckpt rf3_foundry_01_24_latest_remapped.ckpt; do
    path="$HOME/.foundry/checkpoints/$f"
    if [ -f "$path" ]; then
        size=$(stat -f%z "$path" 2>/dev/null || stat -c%s "$path" 2>/dev/null)
        case "$f" in
            rfd3*) expected=2689966080 ;;
            rf3*)  expected=3038422016 ;;
        esac
        pct=$(echo "scale=1; $size * 100 / $expected" | bc)
        sizeMB=$(echo "scale=1; $size / 1048576" | bc)
        expMB=$(echo "scale=0; $expected / 1048576" | bc)
        echo "  $f: ${sizeMB}MB / ${expMB}MB (${pct}%)"
    else
        echo "  $f: NOT FOUND"
    fi
done
echo ""
echo "MPNN checkpoints:"
ls -lh ~/.foundry/checkpoints/*.pt 2>/dev/null
echo ""
# Check if downloads are still running
if pgrep -f "rfd3_foundry" > /dev/null; then echo "⬇️  RFd3 download: RUNNING"; else echo "⏹  RFd3 download: STOPPED"; fi
if pgrep -f "rf3_foundry" > /dev/null; then echo "⬇️  RF3 download: RUNNING"; else echo "⏹  RF3 download: STOPPED"; fi
