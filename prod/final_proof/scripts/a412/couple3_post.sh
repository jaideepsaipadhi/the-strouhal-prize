A=$(dirname $(readlink -f $0)); [ -n "$PREPTOO" ] && STAGE=prep python3 $A/couple.py "$@"; STAGE=post python3 $A/couple.py "$@"
