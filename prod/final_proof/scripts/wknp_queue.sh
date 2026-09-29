#!/bin/sh
# usage: sh wknp_queue.sh jobsfile out.jsonl   (each line: args to wknp_run.py)
while read a; do python "$(dirname $0)/wknp_run.py" $a >> "$2" 2>&1; done < "$1"
