#!/bin/bash
# One-time setup on the desktop: ssh multiplexing to the Alliance clusters, an `alliance-up` shell function,
# and an hourly cron job that runs dedup_duplicates.py --apply. Run from anywhere: bash desktop_dedup_setup.sh
# Undo: crontab -e (delete the dedup_cron.sh line); the ssh blocks and alliance-up are harmless to keep.
set -euo pipefail
HOSTS="nibi fir trillium narval rorqual"
here=$(cd "$(dirname "$0")" && pwd)

mkdir -p ~/.ssh && touch ~/.ssh/config
for h in $HOSTS; do
  grep -qE "^Host .*\b$h\b" ~/.ssh/config && { echo "ssh: $h already configured"; continue; }
  cat >> ~/.ssh/config <<CFG

Host $h
  HostName $h.alliancecan.ca
  User gjones
  ForwardX11 no
  ServerAliveInterval 30
  ServerAliveCountMax 20
  ControlMaster auto
  ControlPath ~/.ssh/cm-%r@%h:%p
  ControlPersist yes
CFG
  echo "ssh: added $h"
done

rc=~/.zshrc; [ -n "${BASH_VERSION:-}" ] && [ ! -f ~/.zshrc ] && rc=~/.bashrc
grep -q "alliance-up()" "$rc" 2>/dev/null || cat >> "$rc" <<'RC'

# open any Alliance ssh socket that is down (one Duo push per dead host); a dead socket file left behind
# would make ssh skip multiplexing, so remove it first
alliance-up() { for h in nibi fir trillium narval rorqual; do ssh -O check $h 2>/dev/null && continue; rm -f "$(ssh -G $h | awk '/^controlpath /{print $2}')"; ssh -fN $h; done; }
RC
echo "alliance-up in $rc"

line="0 * * * * bash $here/dedup_cron.sh >> \$HOME/dedup.log 2>&1"
( crontab -l 2>/dev/null | grep -v dedup_cron.sh || true; echo "$line" ) | crontab -
echo "cron: $line"
echo "Next: open the sockets with alliance-up (or ssh -fN <host> for each), then: bash $here/dedup_cron.sh"
