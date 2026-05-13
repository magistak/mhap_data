#!/usr/bin/env python3
"""
monitor_ram.py: Monitors RAM usage of all user processes and kills them if total exceeds 300 GB.
"""

import subprocess
import time
import os

# Threshold: 200 GB in KB (since ps -o rss outputs in KB)
THRESHOLD_KB = 200 * 1024 * 1024  # 200 GB = 204,800,000 KB

# Check interval in seconds
CHECK_INTERVAL = 10

def get_user_ram_usage_kb():
    """Get total RAM usage of all processes for the current user in KB."""
    user = os.environ.get('USER', os.getlogin())
    try:
        # Run ps command to get RSS for all user processes, sum them
        result = subprocess.run(
            ['ps', '-u', user, '-o', 'rss='],
            capture_output=True,
            text=True,
            timeout=5
        )
        if result.returncode != 0:
            print(f"Error running ps: {result.stderr}", flush=True)
            return 0

        lines = result.stdout.strip().split('\n')
        total_kb = 0
        for line in lines:
            if line.strip():
                try:
                    total_kb += int(line.strip())
                except ValueError:
                    pass
        return total_kb
    except Exception as e:
        print(f"Error getting RAM usage: {e}", flush=True)
        return 0

def get_system_ram_percent():
    """Get system-wide RAM usage percentage."""
    try:
        with open('/proc/meminfo', 'r') as f:
            lines = f.readlines()
        total_kb = None
        available_kb = None
        for line in lines:
            if line.startswith('MemTotal:'):
                total_kb = int(line.split()[1])
            elif line.startswith('MemAvailable:'):
                available_kb = int(line.split()[1])
        if total_kb and available_kb:
            used_kb = total_kb - available_kb
            percent = (used_kb / total_kb) * 100
            return percent
        else:
            return None
    except Exception as e:
        print(f"Error getting system RAM: {e}", flush=True)
        return None

def kill_all_user_processes():
    """Kill all processes for the current user."""
    user = os.environ.get('USER', os.getlogin())
    try:
        print(f"RAM usage exceeded threshold. Killing all processes for user {user}...", flush=True)
        subprocess.run(['pkill', '-u', user], check=False)
    except Exception as e:
        print(f"Error killing processes: {e}", flush=True)

def main():
    print(f"Starting RAM monitor. User threshold: {THRESHOLD_KB / (1024 * 1024):.0f} GB | System threshold: 90%", flush=True)
    print("Checking every 10 seconds...", flush=True)

    while True:
        usage_kb = get_user_ram_usage_kb()
        usage_gb = usage_kb / (1024 * 1024)
        system_percent = get_system_ram_percent()
        if system_percent is not None:
            print(f"Current user RAM usage: {usage_gb:.2f} GB | System RAM usage: {system_percent:.1f}%", flush=True)
        else:
            print(f"Current user RAM usage: {usage_gb:.2f} GB | System RAM usage: N/A", flush=True)

        if usage_kb > THRESHOLD_KB or (system_percent is not None and system_percent >= 90):
            kill_all_user_processes()
            break  # Exit after killing

        time.sleep(CHECK_INTERVAL)

if __name__ == "__main__":
    main()