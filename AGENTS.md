# Agent Instructions

`CLAUDE.md` is the authoritative instruction set — read it first (the Laws,
Rules, read order, and the paper structure map). This file holds the quick
reference only.

**Ground truth is `paper/src/main.tex`** (arXiv:2605.26096, 1993 lines, single
file). Every statement, bound, and constant must be checked against it; the
`.tex` wins over any note, shard, or memory.

**Paper issues are logged in `paper/FINDINGS.md`** — `.tex` typos / notation
slips, load-bearing subtleties, suspected constant errors, open questions. Skim
it before touching a new region of the paper; **append to it** when you find a
new one, citing `paper/FINDINGS.md §Xn` from the source comment where it bites.

**Decomposition artifacts:**
- `paper/shards/shard-*.md` — per-region maps (one logical chunk each).
- `paper/DEPENDENCY_GRAPH.md` — the result DAG + implementation build order.
- `paper/results-dag.mmd` — the standalone mermaid graph of the result DAG.

This repo is **not under git or beads.** Do not `git init` / `bd init` / push
unless the user asks.

## Non-Interactive Shell Commands

Always use non-interactive flags so a command never hangs on a confirmation
prompt: `cp -f`, `mv -f`, `rm -f`, `rm -rf`, `apt-get -y`. `cp`/`mv`/`rm` may be
aliased to `-i` on this system.

<!-- BEGIN BEADS INTEGRATION v:1 profile:minimal hash:ca08a54f -->
## Beads Issue Tracker

This project uses **bd (beads)** for issue tracking. Run `bd prime` to see full workflow context and commands.

### Quick Reference

```bash
bd ready              # Find available work
bd show <id>          # View issue details
bd update <id> --claim  # Claim work
bd close <id>         # Complete work
```

### Rules

- Use `bd` for ALL task tracking — do NOT use TodoWrite, TaskCreate, or markdown TODO lists
- Run `bd prime` for detailed command reference and session close protocol
- Use `bd remember` for persistent knowledge — do NOT use MEMORY.md files

## Session Completion

**When ending a work session**, you MUST complete ALL steps below. Work is NOT complete until `git push` succeeds.

**MANDATORY WORKFLOW:**

1. **File issues for remaining work** - Create issues for anything that needs follow-up
2. **Run quality gates** (if code changed) - Tests, linters, builds
3. **Update issue status** - Close finished work, update in-progress items
4. **PUSH TO REMOTE** - This is MANDATORY:
   ```bash
   git pull --rebase
   bd dolt push
   git push
   git status  # MUST show "up to date with origin"
   ```
5. **Clean up** - Clear stashes, prune remote branches
6. **Verify** - All changes committed AND pushed
7. **Hand off** - Provide context for next session

**CRITICAL RULES:**
- Work is NOT complete until `git push` succeeds
- NEVER stop before pushing - that leaves work stranded locally
- NEVER say "ready to push when you are" - YOU must push
- If push fails, resolve and retry until it succeeds
<!-- END BEADS INTEGRATION -->
