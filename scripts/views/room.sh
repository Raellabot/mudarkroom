# Waits for GitHub's hourly allowance when other runs in the repo have used it up; asking for the allowance is free.
set -- $(gh api rate_limit -q '.resources.core | "\(.remaining) \(.reset)"')
echo "GitHub allowance left: $1"
[ "$1" -ge "${NEED:-40}" ] || { s=$(( $2 - $(date +%s) + 20 )); echo "waiting $s s"; sleep "$s"; }
