#!/bin/bash
# Create/update ~/.ibm_quantum_env (mode 600) with IBM_QUANTUM_TOKEN and IBM_QUANTUM_INSTANCE,
# and make new shells source it. Contains no secrets itself.
#
#   ./setup_ibm_env.sh            # prompts for the API key (hidden); instance is remembered
#   ./setup_ibm_env.sh --no-rc    # do not touch ~/.zshrc / ~/.bashrc
#
# Then load it in the current shell:  source ~/.ibm_quantum_env
set -eu

ENV_FILE="${IBM_ENV_FILE:-$HOME/.ibm_quantum_env}"
EDIT_RC=1; [ "${1:-}" = "--no-rc" ] && EDIT_RC=0

old_instance=""
if [ -f "$ENV_FILE" ]; then
    old_instance=$(sed -n "s/^export IBM_QUANTUM_INSTANCE='\(.*\)'$/\1/p" "$ENV_FILE")
fi

if [ -n "$old_instance" ]; then
    read -r -p "Instance CRN [Enter = keep existing]: " instance
    instance="${instance:-$old_instance}"
else
    read -r -p "Instance CRN (crn:v1:bluemix:...::): " instance
fi
read -r -s -p "New IBM Quantum API key (hidden): " token; echo

[ -n "$instance" ] && [ -n "$token" ] || { echo "Both values are required." >&2; exit 1; }
case "$instance$token" in *"'"*) echo "Values must not contain single quotes." >&2; exit 1;; esac
case "$instance" in crn:*) ;; *) echo "Instance does not look like a CRN (crn:...)." >&2; exit 1;; esac

umask 077
tmp=$(mktemp "${ENV_FILE}.XXXXXX")
printf "export IBM_QUANTUM_TOKEN='%s'\nexport IBM_QUANTUM_INSTANCE='%s'\n" "$token" "$instance" > "$tmp"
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
