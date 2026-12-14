# AI-narrative elicitation: protocol record (written 2026-11-18, 10:10 EST)

All times are EST (log.txt dates are UTC, 5 hours ahead).

- **Prompts.** `system_prompt.txt` and `user_prompt.txt` were fixed at 09:49. Their SHA-256 hashes are in `log.txt`.
- **Pilots.** One query to each provider was run before the protocol was final: `raw/test_claude.json` and `raw/test_openai.*`.
  - The OpenAI pilot used web search and the user's Codex config.
  - Both pilots are excluded from the tally.
- **Runs.** `run_elicitation_cli.sh` made 10 Claude and 10 OpenAI queries from 09:55:22 to 10:01:07.
  - Claude: Claude Code CLI 2.1.287, model `claude-opus-5-5`, our system prompt only, no tools. Every run reports only that model.
  - OpenAI: Codex CLI 0.170.0, model `gpt-5.6-sol`, reasoning effort high, web search disabled, user config ignored. There were zero web-search items in every run.
  - Neither CLI sets the temperature.
- **Tally rule.** `aggregate.jl` was written at about 09:57, while the runs were in progress and before any of the 20 answers had been read.
  - The imposed narrative is the most frequent rank-1 group, where a group is (sorted shocks, observable, form), pooled over both providers.
  - Its window and value are the medians over the runs in that group.
  - The kernel sd is half the median 68 percent range, floored at 0.02 and capped at 0.15. A sign narrative uses sigma = 0.05.
  - Two edits at 10:01:50 changed only syntax (`by = -last` to `by = x -> -last(x)`). The rule was not changed.
- **Result (`narratives_all.csv`).**
  - The strict-group mode is the monetary-policy shock positive (sign) in the federal funds rate, 7 of 20 rank-1 answers. All 7 are Claude.
  - The median window is 1979Q4 to 1980Q1.
  - By episode, Volcker is 12 of 20 (Claude 9, OpenAI 3), the Great Recession 7 (Claude 1, OpenAI 6), the Great Inflation 1.
  - Provider modes: Claude, Volcker monetary sign (7 of 10). OpenAI, Great Recession risk-premium and investment-specific share, on output or investment growth (6 of 10).
