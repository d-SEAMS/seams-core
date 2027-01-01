<!-- https://docs.dseams.info/api/struct_site_ShellRings.md -->

# struct site::ShellRings {#struct-site-shellrings}

## Overview {#overview}

Census, capped-ring count, and broken-ring count for one ion. [More…](#details-structsite-1-1-shell-rings)

## Detailed Documentation {#detailed-documentation}

Census, capped-ring count, and broken-ring count for one ion.

`census` is `shellRingCensus` of `waterRings`. `capped` is how many rings `cappedRings` returns. `broken` is how many rings `brokenRings` returns: one virtual ion bonded to `shell`, appended after `nList`, not the index `ion`. A negative `ion` reports no broken rings.
