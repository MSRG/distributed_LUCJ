#!/usr/bin/env bash
set -euo pipefail

# Reads jobids from jobids.txt (one per line).
# For each jobid, finds the most recent commit across all refs that contains
# files matching "*${jobid}*.json" and restores those files into restored/.
# Logs jobids not found into notfound.txt.
#
# Safe: does not modify git history or perform any checkouts.

JOBID_FILE="jobids.txt"
RESTORE_DIR="restored"
NOTFOUND_FILE="notfound.txt"

if ! git rev-parse --is-inside-work-tree &>/dev/null; then
  echo "Error: not inside a git repository."
  exit 1
fi

if [[ ! -f "$JOBID_FILE" ]]; then
  echo "Error: ${JOBID_FILE} not found. Create it with one job id per line."
  exit 1
fi

mkdir -p "$RESTORE_DIR"
: > "$NOTFOUND_FILE"

# Helper: clean a raw line into a jobid (remove quotes, commas, whitespace)
clean_jobid() {
  local raw="$1"
  # remove leading/trailing whitespace
  raw="${raw#"${raw%%[![:space:]]*}"}"
  raw="${raw%"${raw##*[![:space:]]}"}"
  # remove surrounding single or double quotes if present
  raw="${raw#\"}"; raw="${raw%\"}"
  raw="${raw#\'}"; raw="${raw%\'}"
  # remove a trailing comma if present
  raw="${raw%,}"
  echo "$raw"
}

# Read jobids (preserve order)
mapfile -t RAW_JOBIDS < "$JOBID_FILE"

echo "Loaded ${#RAW_JOBIDS[@]} raw lines from ${JOBID_FILE}."

for raw in "${RAW_JOBIDS[@]}"; do
  jobid="$(clean_jobid "$raw")"
  # skip empty lines after cleaning
  if [[ -z "$jobid" ]]; then
    continue
  fi

  echo "----"
  echo "Searching for files matching *${jobid}*.json ..."

  # Find the most recent commit (across all refs) that touched any path matching the pattern
  # Use --all so we search all branches/tags; use --pretty=format:%H to get commit hash lines only.
  commit="$(git log --all --pretty=format:%H -n 1 -- "*${jobid}*.json" 2>/dev/null || true)"

  if [[ -z "$commit" ]]; then
    echo "  Not found in any commit. Logging to ${NOTFOUND_FILE}."
    echo "${jobid}" >> "$NOTFOUND_FILE"
    continue
  fi

  echo "  Found in commit ${commit}. Listing matching JSON files in that commit..."

  # Find files in that commit that match the jobid pattern. Use git ls-tree to list files in the commit.
  mapfile -t files < <(git ls-tree -r --name-only "$commit" 2>/dev/null | grep -F "${jobid}" | grep -E '\.json$' || true)

  if [[ ${#files[@]} -eq 0 ]]; then
    # This is unlikely if the log matched, but handle defensively.
    echo "  No JSON files matching ${jobid} found in commit ${commit}. Logging to ${NOTFOUND_FILE}."
    echo "${jobid}" >> "$NOTFOUND_FILE"
    continue
  fi

  echo "  Restoring ${#files[@]} file(s):"
  for f in "${files[@]}"; do
    echo "    - ${f}"
    target="${RESTORE_DIR}/${f}"
    mkdir -p "$(dirname "$target")"
    if git show "${commit}:${f}" > "$target" 2>/dev/null; then
      echo "      Restored to ${target}"
    else
      echo "      Failed to restore ${f}"
    fi
  done
done

echo "----"
echo "Done."
echo "Restored files are under '${RESTORE_DIR}/'."
echo "Missing job IDs (not found) are listed in '${NOTFOUND_FILE}'."

