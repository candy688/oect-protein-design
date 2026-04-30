#!/bin/bash
# Robust checkpoint downloader with automatic resume
CKPT_DIR="$HOME/.foundry/checkpoints"
LOG_DIR="$HOME/oect-protein-design/logs"
mkdir -p "$CKPT_DIR" "$LOG_DIR"

download_with_retry() {
    local url="$1"
    local output="$2"
    local logfile="$3"
    local max_retries=100
    local retry=0
    
    while [ $retry -lt $max_retries ]; do
        echo "[$(date)] Attempt $((retry+1))/$max_retries for $(basename $output)" >> "$logfile"
        curl -C - --retry 5 --retry-delay 5 --connect-timeout 30 --max-time 3600 \
            -o "$output" "$url" >> "$logfile" 2>&1
        
        local exit_code=$?
        if [ $exit_code -eq 0 ]; then
            echo "[$(date)] DOWNLOAD COMPLETE: $(basename $output)" >> "$logfile"
            return 0
        fi
        
        retry=$((retry + 1))
        local size=$(stat -f%z "$output" 2>/dev/null || echo 0)
        echo "[$(date)] Attempt failed (exit=$exit_code), downloaded $size bytes so far. Retrying in 15s..." >> "$logfile"
        sleep 15
    done
    echo "[$(date)] FAILED after $max_retries retries: $(basename $output)" >> "$logfile"
    return 1
}

# Download both in parallel
download_with_retry \
    "https://files.ipd.uw.edu/pub/rfd3/rfd3_foundry_2025_12_01_remapped.ckpt" \
    "$CKPT_DIR/rfd3_latest.ckpt" \
    "$LOG_DIR/rfd3_download.log" &
PID1=$!

download_with_retry \
    "https://files.ipd.uw.edu/pub/rf3/rf3_foundry_01_24_latest_remapped.ckpt" \
    "$CKPT_DIR/rf3_foundry_01_24_latest_remapped.ckpt" \
    "$LOG_DIR/rf3_download.log" &
PID2=$!

echo "RFd3 PID: $PID1, RF3 PID: $PID2"
wait $PID1 $PID2
echo "Both downloads completed at $(date)"
