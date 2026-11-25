# How to push changes

*As of 2026-11-25*

`main` is the shared version everyone builds on. Nobody pushes to `main` directly: each member works on
their own branch and opens a pull request (PR), and the PR is merged into `main`.

## Merge order right now

| Order | Branch | Status |
|---|---|---|
| — | `anoushka` (Part 1 structures) | Merged (PR #1) |
| 1 | `member3-hbond` (Part 1 H-bond scores) | PR #2 open; merge next |
| 2 | `member4-motifs` | Branched off `member3-hbond`; merge right after PR #2 |
| 3 | Member 1 and Member 2 Part 2 branches | Start from `main` **after** PR #2 is merged |
| 4 | Member 3 Part 2 scoring | Needs the eight methylation structures and the Member 1 measurements first |

When you merge PR #2 on GitHub, use **"Create a merge commit"**, not "Squash and merge". If you squash,
`member4-motifs` stops lining up with `main` and has to be rebased by hand (see the end of this page).

## Starting a new branch

```
git checkout main
git pull origin main                 # get everyone's merged work
git checkout -b member1-methylspec   # one branch per member/task, e.g. member2-methylate
```

## While you work

```
git status                           # see what you changed
git add path/to/file another/file    # add files by name; avoid "git add ." 
git commit -m "Short description of what changed"
git push -u origin member1-methylspec   # first push; after that just "git push"
```

- Commit small, related changes together, and write the message as what the commit does.
- **Don't commit** `.venv/`, `tools/`, large raw downloads, or anything with passwords or keys. Check
  `git status` before every commit.
- Keep your files in your own areas (`results/member2/`, `src/hdprep/`, `docs/member1_*.md`, …).
  The shared files that cause conflicts are `README.md`, `Makefile` and `config/config.yaml`: in those,
  only edit your own section, and add new sections under your own member heading.

## Opening a pull request

```
gh pr create --base main --fill      # or use the "Compare & pull request" button on GitHub
```

In the description, say what changed, what you ran to check it (`make test`, a manifest check, …), and
anything the next member needs to know. Ask one other member to look it over before merging.

## Keeping your branch up to date

If `main` changed after you started (for example PR #2 got merged), bring those changes in before
opening or merging your PR:

```
git checkout main
git pull origin main
git checkout your-branch
git merge main                       # fix any conflicts, then:
git add <the fixed files>
git commit
git push
```

**Conflicts:** Git marks the clashing parts of the file with `<<<<<<<`, `=======` and `>>>>>>>`. Keep
both members' text where both are needed (usual case in `README.md`), delete the markers, then `git add`
the file. If unsure, ask the owner of the other change before deleting their lines.

## Member 4: branch built on top of `member3-hbond`

`member4-motifs` contains all of `member3-hbond` plus your own commit, so it can't merge before PR #2.

- **Until PR #2 is merged:** open your PR with `--base member3-hbond` so it only shows your own
  changes, or wait and open it against `main` afterwards.
- **After PR #2 is merged with a merge commit:** update and retarget to `main`:
  ```
  git checkout main && git pull origin main
  git checkout member4-motifs
  git merge main
  git push
  gh pr edit --base main             # only if your PR was opened against member3-hbond
  ```
  The PR then shows only your commit.
- **If PR #2 was squash-merged instead:** move just your own commit onto `main`:
  ```
  git checkout main && git pull origin main
  git checkout member4-motifs
  git rebase --onto main 995f270     # 995f270 = last member3-hbond commit your branch was built on
  git push --force-with-lease
  ```

## Things not to do

- Don't push to `main` directly or merge your own PR without anyone else seeing it.
- Don't use `git push --force` on a branch someone else built on (`member3-hbond` while Member 4 depends
  on it). `--force-with-lease` on your own branch only, and only after a rebase.
- Don't delete or rewrite another member's files to make a conflict go away; ask first.
