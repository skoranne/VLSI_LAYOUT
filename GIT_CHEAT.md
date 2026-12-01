# Git and GitHub cheat sheet

A beginner's reference for the everyday workflow. The examples use this repo
(`skoranne/VLSI_LAYOUT`, default branch `master`).

## The mental model (read this first)

- **Commit**: a saved snapshot of the files. Each commit has an id (`ba32f1a`) and a message.
- **Branch**: a movable label that points at the newest commit of one line of work.
  `master` is the main line. A feature branch is a side line that you merge back when it works.
- **Working tree → staging area → commit**: you edit files, choose which changes go into the next
  snapshot (`git add`), then save that snapshot (`git commit`).
- **Local vs remote**: your clone is a full copy of the repository. `origin` is the copy on GitHub.
  Nothing reaches GitHub until you `git push`.
- **git** is the version-control tool. **gh** is GitHub's command-line tool, used for pull
  requests, issues and cloning.

---

## 1. Get a repository

```sh
gh auth login                          # once per machine: log in to GitHub
gh repo clone skoranne/VLSI_LAYOUT     # download the repo plus its history, sets up 'origin'
cd VLSI_LAYOUT
git lfs pull                           # this repo stores *.oas/*.gds/*.gz in Git LFS
```
`git clone git@github.com:skoranne/VLSI_LAYOUT.git` does the same without `gh`.

## 2. Look before you act

```sh
git status                    # what changed, what is staged, which branch you are on
git diff                      # unstaged changes, line by line
git diff --staged             # what the next commit will contain
git log --oneline --graph -15 # recent history as a compact graph
git show ba32f1a              # one commit: its message and its diff
```
Run `git status` before and after everything. It usually tells you the next command to run.

## 3. One branch per feature (yes, always)

**Why a branch for every feature or fix?** It keeps `master` working at all times. Each feature
can be reviewed, tested, reverted or abandoned on its own. You can also have several features in
progress at once. Starting a branch is cheap; untangling mixed work on `master` is not.

```sh
git switch master
git pull                                   # start from the latest master
git switch -c fix/ctr-parser-gc-grow       # create a new branch and move onto it
```
Name branches by kind and topic: `fix/...`, `feat/...`, `perf/...`, `doc/...`.
`git switch <name>` moves between existing branches, and `git branch` lists them.
Commit or stash your changes before switching (see 8).

## 4. Commit: stage exactly what belongs together

This is the way the CTR fix commit (`ba32f1a`) was made:
```sh
git add src/controlparser.f90 src/datastructures.f90 CLAUDE.md   # stage named files only
git diff --staged --stat                                         # check what is staged
git commit                    # opens an editor for the message
git commit -m "Short summary" # one-line message
git commit -F msg.txt         # long message from a file
```
- Do not use `git add .` in this repo. `src/` is full of build output (`*.o`, `*.exe`) and
  multi-GB `.bin` data that must never be committed.
- `git add -p file` lets you pick individual hunks, which helps when one file holds two
  unrelated changes.
- A good message has a one-line summary (about 70 characters), a blank line, then *why* the
  change was made and how you tested it.

## 5. Merge a finished branch back into master

**Fast-forward**: if `master` has not moved since you branched, merging just slides the
`master` label forward to your branch tip. No extra merge commit is created and history stays a
straight line.
```sh
git switch master
git merge --ff-only fix/ctr-parser-gc-grow   # fails safely if a fast-forward is impossible
git push                                     # publish master to GitHub
git branch -d fix/ctr-parser-gc-grow         # delete the merged branch label
```
If `--ff-only` refuses, `master` gained commits in the meantime. Rebase the branch onto it,
then merge again:
```sh
git switch fix/ctr-parser-gc-grow
git rebase master               # replay your commits on top of the new master
git switch master && git merge --ff-only fix/ctr-parser-gc-grow
```

## 5b. Bring several branches and `origin/master` together (multiway merge)

Use this when several local development branches have piled up and `origin/master` has also
moved (other machines or PRs). The goal is one local `master` that contains all of them.

**Step 1: take stock.** Find out which branches still have work that is not on `master`.
```sh
git fetch origin                                   # see the newest origin/master first
git branch -a                                      # all local and remote branches
for b in $(git for-each-ref --format='%(refname:short)' refs/heads); do
  echo "$b: $(git rev-list --count origin/master..$b) commits not in origin/master"
done
git worktree list                                  # branches checked out in other folders
```
A branch with 0 commits ahead is already merged, so it can be left alone or deleted.

**Step 2: merge `origin/master` into each live branch first.** This resolves conflicts once per
feature, on the branch where you know the code best. Rebuild and test there, and commit the merge.
```sh
git switch stress-rotated-array
git merge origin/master          # stops at conflicts
git status                       # lists "both modified" files
# edit the files and remove the <<<<<<< ======= >>>>>>> blocks
# (keep both sides when both added different things)
git add <resolved files>
# build and run the quick regressions, then:
git commit                       # records the merge, with a message saying how it was resolved
```
Useful commands during a conflict:
- `git diff --name-only --diff-filter=U` lists the files that are still unresolved.
- `git checkout --theirs <f>` or `git checkout --ours <f>` takes one side of a whole file.
- `git merge --abort` returns to the state before the merge.

**Step 3: update `master` and fold the branches in.**
```sh
git switch master
git merge --ff-only origin/master       # local master catches up with GitHub (no merge commit)
git merge --ff-only stress-rotated-array
```
After step 2, a branch already contains `origin/master`. Master can then simply slide forward
(fast-forward), and no extra merge commit is made.

When there are two or more live branches, fold them in with one of these:
- One at a time: `git merge feat/a`, then `git merge feat/b`. You get one merge commit each and
  conflicts are handled per branch. This is the safer choice.
- An **octopus merge**: `git merge feat/a feat/b feat/c` makes a single commit with several
  parents. Git refuses an octopus merge if any conflict needs manual resolution. Use it only
  when the branches touch different files; otherwise merge them one by one.

**Step 4: verify, publish and clean up.**
```sh
for b in feat/a feat/b origin/master; do
  git merge-base --is-ancestor $b master && echo "$b is in master"
done
git log --oneline --graph -20           # check the shape of the history
git rev-list --left-right --count master...origin/master   # "N 0": N commits to push, none missing
git push origin master                  # publish (only after the build and tests pass)
git branch -d feat/a feat/b             # -d deletes only branches that are fully merged
git worktree prune                      # forget worktrees whose folders are gone
```
Never resolve conflicts by blindly taking one side for every file. Read each conflict block.
In this repo the common cases are:
- build lists (`DEPENDENCIES.txt`, `CORE_SRCS` in `db/Makefile`) where both sides added a file:
  keep both;
- two new routines added at the same spot: keep both;
- the same fix made twice with different wording: keep one.

## 6. Pull requests (PRs) on GitHub

A PR asks "please merge my branch". It shows the diff, runs checks, and lets you (or others)
comment before merging. It is also a good record even when you work alone.
```sh
git push -u origin fix/ctr-parser-gc-grow   # upload the branch (-u: remember the link)
gh pr create --base master --fill           # open a PR; --fill takes title/body from commits
gh pr view --web                            # open it in the browser
gh pr checks                                # CI status, if any
gh pr merge --squash --delete-branch        # merge on GitHub (or --merge / --rebase)
git switch master && git pull               # bring the merged result back locally
```
Other useful commands: `gh pr list` and `gh pr checkout 12` (fetch someone else's PR #12 to test it).

## 7. Stay in sync with GitHub

```sh
git fetch            # download new commits, change nothing locally
git pull             # fetch, then update your current branch
git push             # upload your current branch
git push -u origin <branch>   # first push of a new branch
```
Never `git push --force` to `master`. On your own feature branch, after a rebase, use
`git push --force-with-lease`; it refuses if someone else pushed in the meantime.

## 8. Undo things (from mild to strong)

| Situation | Command |
|---|---|
| Discard edits to one file | `git restore src/foo.f90` |
| Unstage a file (keep the edits) | `git restore --staged src/foo.f90` |
| Fix the last commit's message or add a forgotten file | `git add f; git commit --amend` (only if not pushed) |
| Undo a pushed commit safely | `git revert <id>` (adds a new commit that reverses it) |
| Park unfinished work to switch branches | `git stash` … later `git stash pop` |
| "I lost a commit / reset too far" | `git reflog`, then `git switch -c rescue <id>` |

`git reflog` lists every position HEAD has been at, so you can almost always recover committed
work. `git reset --hard` and `git clean -fd` do destroy *uncommitted* work, so read the
`git status` output before using them.

## 9. Find the commit that broke something: `git bisect`

Bisect does a binary search through history: about 10 test runs search 1000 commits.
Example: the FASCL regression fails at HEAD. The likely culprit is `cf97392`, which added
environment-variable expansion; bisect proves it instead of guessing.
```sh
git bisect start
git bisect bad                 # current commit is broken
git bisect good a5909fc        # this older commit was fine
# git now checks out a commit in the middle. Build, test, then tell it the result:
git bisect good                # or: git bisect bad
# ...repeat until it prints "<id> is the first bad commit"
git bisect reset               # return to where you started
```
Automatic version: the script must exit 0 for good, 1–127 for bad, and 125 for "can't test, skip".
```sh
git bisect start HEAD a5909fc
git bisect run bash -c 'cd src && make -f Makefile.ifx all >/dev/null 2>&1 || exit 125;
                        bash db/regressions/fascl/run_fascl_regression.sh ./MAGPARSER.exe'
git bisect reset
```

## 10. Archaeology: who, when, why

```sh
git log --oneline -- src/controlparser.f90   # history of one file
git log -S ExpandEnvVars --oneline           # commits that added/removed this text
git blame -L 126,140 src/controlparser.f90   # last commit to touch each line
git log --author=Koranne --since=2.weeks
git diff master..fix/ctr-parser-gc-grow      # what a branch changes relative to master
```

---

## Tips and tricks

- **Second checkout with `git worktree`**: check out another branch in a separate folder
  without disturbing your main one, for example to build `master` and a feature branch side by
  side for an A/B comparison:
  `git worktree add ../VL_master master` … `git worktree remove ../VL_master`.
- **Large files go in LFS**: `.gitattributes` routes `*.oas *.gds *.gz *.zstd` through Git LFS.
  Files committed before that rule existed show as "modified" with identical content.
  `git add --renormalize .` converts them in one dedicated commit.
- **Ignore build junk**: list patterns such as `*.o`, `*.mod`, `*.exe` and `MTL_TEMP_*/` in
  `.gitignore`, so that `git status` shows only real changes.
- **Tag releases**: `git tag -a v1.0 -m "paper submission"` then `git push --tags`, so you can
  always rebuild the exact code behind a result.
- **Pretty log alias**: `git config --global alias.lg "log --oneline --graph --decorate -20"`,
  then `git lg`.
- **Commit messages and attribution**: commits from this session end with a
  `Co-Authored-By:` line. Keep or drop it as you like.

## The everyday loop (copy this)

```sh
git switch master && git pull               # 1. up to date
git switch -c feat/my-feature               # 2. new branch per feature
#   ... edit, build, test ...
git status && git diff                      # 3. review
git add <specific files>                    # 4. stage
git commit                                  # 5. snapshot (repeat 3-5 as needed)
git push -u origin feat/my-feature          # 6. upload
gh pr create --base master --fill           # 7. open PR (or merge locally with --ff-only)
gh pr merge --squash --delete-branch        # 8. merge
git switch master && git pull               # 9. back to master, updated
```
