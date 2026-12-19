---
name: write-research-note
description: Create, update, and organize agent-written Markdown research notes in the LM_research_notes repository at /home/users/diamant/repos/LM_research_notes. Use when the user asks to add a research note, capture findings, summarize sources into a durable note, document a research decision, update a project note index, or preserve research context for later agents.
---

# Write Research Note

## Overview

Use this skill to add durable, source-grounded Markdown research notes to the user's dedicated notes repository. Treat that repository's `AGENTS.md` as the highest-priority local contract for directory layout, note format, linking, indexing, and git workflow. (`CLAUDE.md` in that repo is a symlink to `AGENTS.md`; they are the same contract.)

This skill is agent-neutral. Codex invokes it as `$write-research-note`; Claude Code and Antigravity CLI (`agy`) invoke it as `/write-research-note`.

## Target Repository

Use this notes repository by default:

```text
/home/users/diamant/repos/LM_research_notes
```

The expected remote is:

```text
git@github.com:ndiamant/LM_research_notes.git
```

If the current task is running in a different repository, use the notes repository path above when it is available and writable. If the path is not available or not writable in the current sandbox, report that clearly. Do not silently write research notes into the current project repository unless the user explicitly asks.

## Workflow

1. Locate the target notes repository. Prefer `/home/users/diamant/repos/LM_research_notes`; if already in that repo, use the current checkout.
2. Read the target notes repository's `AGENTS.md`.
3. Identify the target project. If the user does not specify one, infer a concise project slug from the request and existing `projects/` folders.
4. Use the repository's required date convention. If none is specified, use the local date in the user's configured timezone.
5. Create the project folder, date folder, and project `README.md` index when missing.
6. Write the note as Markdown with YAML frontmatter and the section structure required by `AGENTS.md`.
7. Copy key figures (small PNGs) into the note's companion folder and embed them, following the `Figures` section of `AGENTS.md`.
8. Link related notes using GitHub-compatible relative Markdown links when they influenced the reasoning, provide background, contain supporting evidence, or record a related decision.
9. Update the project index with a relative link to the new or changed note.
10. Review the diff for unrelated changes before committing.
11. Follow the notes repo's git workflow. Commit completed changes locally, then attempt the configured push if requested or required. If pushing fails because network access, authentication, sandboxing, or the remote is unavailable, report the commit hash and failure.

## Note Writing Rules

- Prefer concise, source-grounded notes over broad summaries.
- Preserve uncertainty. Label speculative, inferred, or unresolved claims.
- Do not overwrite, move, or rename existing notes unless the user explicitly asks.
- When editing an existing note, preserve useful links and frontmatter unless the task requires changing them.
- Use relative repo links, not absolute filesystem paths, for links intended to render on GitHub.
- Include enough context that a future agent can understand the finding or decision without reconstructing the full conversation.

## Command Provenance

When a note documents work that involved running commands, include enough command provenance for a future agent to reproduce, audit, or resume the work.

Record:

- exact commands for workflow submission, execution, validation, recovery, and reruns;
- script paths when command bodies live in durable scripts;
- important environment setup such as modules, env vars, working directories, roots, queues, and job dependencies;
- job IDs, run IDs, checkpoint paths, or output roots when relevant;
- deviations from the original plan and the commands used to patch or recover the run.

Do not inline large generated scripts when they are available as durable files. Link to the scripts and include the minimal command block needed to rerun them.

## Figures

Include small PNG figures when a plot shows the finding better than prose. `AGENTS.md` in the notes repo has the full rules; in short:

- Copy figures into `projects/<project>/<YYYY-MM-DD>/<note-slug>/` and embed them with `![alt](<note-slug>/figure.png)`. Do not rely on `$SCRATCH` paths, which are purged.
- Aim for under 200 KB per image; ask the user before adding one over 500 KB. Quantizing to 256 colors with Pillow usually shrinks plots 2–3x.
- Add a one-sentence caption stating the takeaway, and record the command that produced the figure.

## Related Notes

Before writing, search existing project notes for likely related material. Use filenames, project indexes, headings, tags, and keyword search. Link only notes that are actually relevant to the new note's reasoning or context.

In a `Related Notes` section, include a short reason for each link:

```md
- [Prior baseline](../2026-07-16/prior-baseline.md): Establishes the assumptions reused here.
```

If a related note materially affects the conclusion, also mention it in `Summary` or `Details`.

## Source Handling

When the user provides source material, cite it directly in the `Sources` section. When using web sources, include links. When using local files, link to the repo path if the file is inside the repository.

If more source gathering is needed and the user has not asked for live research, ask before browsing or making external calls unless the answer would otherwise be obviously incomplete.

## Git Handling

On this Stanford Sherlock server, add notes on the `sherlock` branch. Before editing, confirm the notes repository is on `sherlock`, or switch to it if doing so will not disturb unrelated local work. Commit completed note changes to `sherlock`, then attempt to push `sherlock` to `origin/sherlock`.

Before staging, run `git status` and inspect the relevant diff. Stage only files related to the note task unless the user explicitly asks otherwise.

Use small commit messages that describe the durable repository change, for example:

```text
Add note on transformer scaling assumptions
Update retrieval project notes
```

If the repository has no git remote or the push cannot complete, leave the local commit in place and tell the user exactly what happened.
