`seams` refuses an entry of `--water-types`, `--ion-types` or `--guest-types`
that is no type and exits with 2, whatever the command. The first of them
aborted the program. The second dropped the rest of its list unless the command
was `ions`.
