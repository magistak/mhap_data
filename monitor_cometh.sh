#!/bin/bash

DIR="cometh/raw_parquet"
LIMIT=$((1024 * 1024 * 1024 * 1024))  # 1 TB

while true; do
    echo "$(date): checking size..."
    PIDS=$(pgrep -f run_all_cometh.py)

    if [ -z "$PIDS" ]; then
        echo "No run_all_cometh.py processes running. Exiting."
        break
    fi

    size=$(du -sb "$DIR" | awk '{print $1}')

    if [ "$size" -gt "$LIMIT" ]; then
        echo "Directory exceeds limit: $((size / 1024 / 1024 / 1024)) GB. Killing processes:"
        echo "$PIDS"

        for pid in $PIDS; do
            kill -9 "$pid"
        done
        break
    fi

    sleep 1800 # Sleep for 30 minutes
done
