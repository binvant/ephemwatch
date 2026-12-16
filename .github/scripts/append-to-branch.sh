#!/usr/bin/env bash
# Adds one file to a branch and pushes the branch.
#
# Usage: append-to-branch.sh BRANCH SOURCE_FILE DEST_PATH MESSAGE
#
# DEST_PATH is the path of the file in the branch, for example
# independent-timing/2026-12-16/023512Z_run-123.json.
#
# The script does not replace or delete a file on the branch, and it does not force the push.
# The branch keeps all earlier files and its full history. If a different run pushes first,
# the script reads the branch again and tries again. If the branch does not exist, the script
# makes it with no parent commit.
#
# Environment:
#   REMOTE_URL     the repository URL, with a token if the push must have one (required)
#   OBJECT_FORMAT  the hash format of the repository (default: sha256)
#   ATTEMPTS       the maximum number of push attempts (default: 5)
#   DELAY_S        the wait before the second attempt, in seconds (default: 3)
#   COMMIT_NAME    the commit author (default: ephemwatch-bot)
#   COMMIT_EMAIL   the commit email (default: ephemwatch-bot@users.noreply.github.com)
#
# Exit status: 0 when the file is on the branch, 1 when the save failed, 2 for incorrect usage.
set -euo pipefail

if [[ $# -ne 4 ]]; then
  echo "usage: $0 BRANCH SOURCE_FILE DEST_PATH MESSAGE" >&2
  exit 2
fi
branch=$1
src=$2
dest=$3
msg=$4
: "${REMOTE_URL:?set REMOTE_URL to the repository URL}"
format=${OBJECT_FORMAT:-sha256}
attempts=${ATTEMPTS:-5}
delay=${DELAY_S:-3}
name=${COMMIT_NAME:-ephemwatch-bot}
email=${COMMIT_EMAIL:-ephemwatch-bot@users.noreply.github.com}

case $dest in
  "" | /* | ../* | */../* | */.. | ..)
    echo "DEST_PATH must be a relative path in the branch: $dest" >&2
    exit 2
    ;;
esac
if [[ ! -f $src ]]; then
  echo "The source file does not exist: $src" >&2
  exit 1
fi
src=$(realpath "$src")

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

# One attempt in a new clone. Exit status: 0 saved, 3 push rejected (try again), other: failed.
attempt() (
  dir="$work/$1"
  git init -q --object-format="$format" -b "$branch" "$dir"
  cd "$dir"
  git remote add origin "$REMOTE_URL"

  rc=0
  git ls-remote --exit-code origin "refs/heads/$branch" > /dev/null || rc=$?
  if [[ $rc -eq 0 ]]; then
    git fetch -q --depth 1 origin "refs/heads/$branch"
    git checkout -q -B "$branch" FETCH_HEAD
  elif [[ $rc -ne 2 ]]; then
    echo "Cannot read the remote (git ls-remote exit status $rc)." >&2
    exit 1
  fi

  if [[ -e $dest ]]; then
    if cmp -s "$src" "$dest"; then
      echo "$dest is already on $branch with the same content."
      exit 0
    fi
    echo "$dest is already on $branch with different content. The script does not replace it." >&2
    exit 1
  fi
  mkdir -p "$(dirname "$dest")"
  cp "$src" "$dest"
  git add -- "$dest"
  git -c user.name="$name" -c user.email="$email" commit -q -m "$msg"
  if git push -q origin "HEAD:refs/heads/$branch"; then
    echo "Saved $dest on $branch."
    exit 0
  fi
  exit 3
)

for ((i = 1; i <= attempts; i++)); do
  rc=0
  attempt "$i" || rc=$?
  if [[ $rc -ne 3 ]]; then
    exit "$rc"
  fi
  if [[ $i -lt $attempts ]]; then
    echo "The push was rejected (attempt $i of $attempts). Trying again." >&2
    sleep $((i * delay + RANDOM % (delay + 1)))
  fi
done
echo "The push failed after $attempts attempts." >&2
exit 1
