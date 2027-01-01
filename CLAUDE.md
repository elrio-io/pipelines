# CLAUDE.md

Pipelines for [elrio](https://github.com/elrio-io/elrio). [README.md](README.md) says how the
repository is laid out and how to run the tests. `AGENTS.md` is a symbolic link to this file.

- A change to a pipeline comes with a test on samples whose right answer is known. See the
  test fail before the change, and pass after it.
- Each pipeline's `README.md` is its guide, for a scientist who doesn't read its code. Update
  it in the same change, and run every command in it.
- Software is pinned. After editing a `pixi.toml`, run `pixi lock` in its folder and keep both
  files. Keep both platforms: a Mac with an Apple chip uses `linux-aarch64`.
- Never change or move a tag that has been published. A new version is a new tag, such as
  `rnaseq-v1.1`.
- Keep test data small, because git keeps every old copy for good. Don't add real people's
  reads, or data whose license doesn't allow sharing it.
- Keep the license of anything taken from elsewhere, in the file itself.
- Everyone can read this repository. Nothing about a business goes here, and no links to an
  agent's own sessions.
- Only a developer merges, and only a developer makes a tag.
