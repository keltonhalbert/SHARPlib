# Beads

Issues for this repo live in beads (`bd`). `bd <command> --help` documents every flag.

```bash
bd ready                                  # unblocked work
bd show <id>                              # description, design, notes, dependencies
bd update <id> --claim                    # start work
bd create --title=... --description=... --type=task|bug|feature --priority=0-4 [--parent=<id>]
bd dep add <issue> <depends-on>
bd update <id> --append-notes=...         # --notes replaces what is there
bd close <id> --reason=...
```

- Set text with flags. `bd edit` opens an editor and hangs an agent.
- Record findings in the issue they came from: plans in its design field, findings in its notes, the outcome in its close reason. If a finding needs its own work, create an issue. If it explains code, write a comment there.
- Use `bd remember` sparingly. Every memory loads into every session, so save one only when future sessions on unrelated issues would go wrong without it, and no issue, comment or doc can hold it. Check `bd memories` first and update an existing one with `--key`. Remove a memory with `bd forget` once it stops being true.
- `AGENTS.md` holds the owner's standing rules. If you think one is missing, propose it to the owner.
- Run `bd dolt push` or `bd dolt pull` only when asked.
