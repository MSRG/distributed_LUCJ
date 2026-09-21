#!/bin/bash
# Create/update ~/.ibm_quantum_env (mode 600) with IBM_QUANTUM_TOKEN, IBM_QUANTUM_INSTANCE and (optional) IBM_QUANTUM_INSTANCE_EU,
# and make new shells source it. Contains no secrets itself.
#
#   ./setup_ibm_env.sh            # prompts for each value; Enter keeps the existing API key / instances
#   ./setup_ibm_env.sh --no-rc    # do not touch ~/.zshrc / ~/.bashrc
#
# Then load it in the current shell:  source ~/.ibm_quantum_env
set -eu

ENV_FILE="${IBM_ENV_FILE:-$HOME/.ibm_quantum_env}"
EDIT_RC=1; [ "${1:-}" = "--no-rc" ] && EDIT_RC=0

old_token=""; old_instance=""; old_eu=""
if [ -f "$ENV_FILE" ]; then
    old_token=$(sed -n "s/^export IBM_QUANTUM_TOKEN='\(.*\)'$/\1/p" "$ENV_FILE")
    old_instance=$(sed -n "s/^export IBM_QUANTUM_INSTANCE='\(.*\)'$/\1/p" "$ENV_FILE")
    old_eu=$(sed -n "s/^export IBM_QUANTUM_INSTANCE_EU='\(.*\)'$/\1/p" "$ENV_FILE")
fi

if [ -n "$old_instance" ]; then
    read -r -p "Instance CRN [Enter = keep existing]: " instance
    instance="${instance:-$old_instance}"
else
    read -r -p "Instance CRN (crn:v1:bluemix:...::): " instance
fi
if [ -n "$old_token" ]; then
    read -r -s -p "IBM Quantum API key (hidden) [Enter = keep existing]: " token; echo
    token="${token:-$old_token}"
else
    read -r -s -p "IBM Quantum API key (hidden): " token; echo
fi
if [ -n "$old_eu" ]; then
    read -r -p "EU instance CRN for ibm_aachen [Enter = keep existing]: " eu
    eu="${eu:-$old_eu}"
else
    read -r -p "EU instance CRN for ibm_aachen [Enter = none]: " eu
fi

[ -n "$instance" ] && [ -n "$token" ] || { echo "Both values are required." >&2; exit 1; }
case "$instance$token$eu" in *"'"*) echo "Values must not contain single quotes." >&2; exit 1;; esac
case "$instance" in crn:*) ;; *) echo "Instance does not look like a CRN (crn:...)." >&2; exit 1;; esac
case "$eu" in ""|crn:*) ;; *) echo "EU instance does not look like a CRN (crn:...)." >&2; exit 1;; esac

umask 077
tmp=$(mktemp "${ENV_FILE}.XXXXXX")
printf "export IBM_QUANTUM_TOKEN='%s'\nexport IBM_QUANTUM_INSTANCE='%s'\n" "$token" "$instance" > "$tmp"
[ -n "$eu" ] && printf "export IBM_QUANTUM_INSTANCE_EU='%s'\n" "$eu" >> "$tmp"
chmod 600 "$tmp"
mv "$tmp" "$ENV_FILE"
echo "Wrote $ENV_FILE ($(stat -f '%Lp' "$ENV_FILE" 2>/dev/null || stat -c '%a' "$ENV_FILE"))"

if [ $EDIT_RC -eq 1 ]; then
    line="[ -f \"$ENV_FILE\" ] && source \"$ENV_FILE\""
    for rc in "$HOME/.zshrc" "$HOME/.bashrc"; do
        [ -f "$rc" ] || continue
        grep -qF "$ENV_FILE" "$rc" || { printf '\n# IBM Quantum credentials\n%s\n' "$line" >> "$rc"; echo "Added source line to $rc"; }
    done
fi
echo "Load now with: source $ENV_FILE"
