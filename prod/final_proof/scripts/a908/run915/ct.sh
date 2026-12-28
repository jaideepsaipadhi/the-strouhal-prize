# ct.sh STAGE PART script args : a script in the environment of the cells
s=$1; a=$2; shift 2; sed '/^if \[ \$p/d; /^s=\$1/d; s/; mkdir -p \$D//; s/mkdir -p \$D//' /tmp/w915/cells.sh > /tmp/w915/ct_env.sh; . /tmp/w915/ct_env.sh; python3 "$@"
