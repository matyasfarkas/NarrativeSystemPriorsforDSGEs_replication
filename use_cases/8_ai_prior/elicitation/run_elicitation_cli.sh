#!/bin/zsh
# 2026-11-18: AI-elicited narrative prior (sec:ai_prior, app:ai_prompt), subscription route (no API keys).
# Claude: Claude Code CLI (claude -p), model claude-opus-5-5, our system prompt replaces the default one, no tools, no
# settings or memory (run from an empty folder), no session saved. OpenAI: Codex CLI (codex exec), model gpt-5.6-sol,
# reasoning effort high, web search disabled, user config ignored, read-only sandbox, ephemeral session, empty folder;
# Codex has no separate system prompt, so the system prompt is placed before the user prompt. Neither CLI sets the
# temperature. N independent queries each (fresh session per query). Earlier pilots: raw/test_*.
# Output: raw/claude_<i>.json, raw/openai_<i>.{jsonl,txt}, log.txt.
set -u
D=${0:A:h}; N=${N:-10}; CM=claude-opus-5-5; OM=gpt-5.6-sol
SYS=$(cat "$D/system_prompt.txt"); USR=$(cat "$D/user_prompt.txt"); LOG="$D/log.txt"
E=$(mktemp -d "${TMPDIR:-/tmp}/aiprior_empty.XXXX")
{ echo "date $(date -u +%Y-%m-%dT%H:%M:%SZ) claude_cli $(claude --version) codex_cli $(codex --version) claude_model $CM openai_model $OM N $N"
  shasum -a 256 "$D/system_prompt.txt" "$D/user_prompt.txt"; } | tee -a "$LOG"
cd "$E"
for i in $(seq 1 $N); do
  claude -p --model $CM --system-prompt "$SYS" --tools "" --setting-sources project --no-session-persistence \
    --output-format json "$USR" > "$D/raw/claude_$i.json" 2>> "$LOG" </dev/null
  echo "claude $i rc $? models $(jq -c '.modelUsage|keys' "$D/raw/claude_$i.json") $(date -u +%H:%M:%S)" | tee -a "$LOG"
  codex exec --ephemeral --ignore-user-config --skip-git-repo-check -s read-only -C "$E" -m $OM \
    -c model_reasoning_effort='"high"' -c web_search='"disabled"' --json -o "$D/raw/openai_$i.txt" \
    "$SYS

$USR" > "$D/raw/openai_$i.jsonl" 2>> "$LOG" </dev/null
  echo "openai $i rc $? websearch_items $(grep -c web_search "$D/raw/openai_$i.jsonl") $(date -u +%H:%M:%S)" | tee -a "$LOG"
done
echo "==ELICITATION DONE==" | tee -a "$LOG"
