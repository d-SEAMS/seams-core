# News fragments

One file for each user-visible change, in the same commit as the change.

Name: `+slug.<type>.md` or `<github-issue>.<type>.md`.

Types (Keep a Changelog): `added`, `changed`, `deprecated`, `removed`,
`fixed`, `security`.

Write `changelog.d/<version>/+slug.added.md`. `<version>` is the release
that change will ship in. Do not add the file at the top of this
directory: those files are the 2.14.0 set.

The release cut reads `changelog.d/<version>` and writes that section
into `CHANGELOG.md`. With no fragments the section is the heading and
the ship date. The 2.14.0 files stay in place.
