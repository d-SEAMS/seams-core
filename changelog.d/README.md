# News fragments

One file for each user-visible change, in the same commit as the change.

Name: `+slug.<type>.md` or `<github-issue>.<type>.md`.

Types (Keep a Changelog): `added`, `changed`, `deprecated`, `removed`,
`fixed`, `security`.

```
towncrier create -c "Short present-tense note." +slug.added.md
```

The release cut reads `changelog.d/<version>` and writes that section
into `CHANGELOG.md`. It leaves the 2.14.0 fragments at the top of this
directory in place.
