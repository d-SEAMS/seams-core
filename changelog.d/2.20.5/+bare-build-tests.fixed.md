The test suite passes in a build with `-Dwith_chemfiles=disabled` and
`-Dwith_plumed=disabled`. The two tests that fail when `plumed` is installed
without the plugin belong to builds that allow PLUMED, and the test of the page
examples leaves out those on files that only chemfiles reads and names them.
