<!-- https://docs.dseams.info/stats.md -->

# Usage & Adoption Statistics {#usage-adoption-statistics}

Public, aggregate adoption and distribution metrics for `d-SEAMS (seams-core)` are refreshed automatically each week from public registry and scholarly APIs.
Machine-readable snapshot (including longitudinal history): [stats.json](https://docs.dseams.info/_static/stats.json).

> **Note.** **Privacy guarantee**: `seams` and `libyodaLib` contain **zero** runtime telemetry and never phone home. All figures below come exclusively from public package registries, GitHub Releases, Zenodo, open bibliographic indexes, and cookieless Antics documentation aggregates.

| Metric | Value | Scope |
| --- | --- | --- |
| Total Downloads | 7,276 | PyPI + GitHub + Zenodo |
| GitHub Community | 44 stars \| 10 forks | 37 releases (v2.16.4) |
| Scholarly Citations | 21 | 3 tracked DOI(s) |
| Docs Traffic (30d) | 18,635 views | 1,541 visitor-days (Antics) |

![Bar chart of d-SEAMS (seams-core) cumulative downloads by distribution channel](_images/adoption_summary.svg)

*Cumulative tracked downloads as of 2026-12-17 UTC (updated weekly via GitHub Actions).*

## Package Registries & Releases {#package-registries-releases}

| Channel | Package / Artifact | Latest | Total Downloads | Recent / Notes |
| --- | --- | --- | --- | --- |
| PyPI | pydseamslib | 2.16.4 | 6,623 | 3,926 (30d), 19 releases |
| GitHub Releases | Release assets & installers | v2.16.4 | 149 | 37 tagged releases |

## Scholarly Impact & Reproducibility Archives {#scholarly-impact-reproducibility-archives}

| Source | Identifier | Citations / Downloads | Views / Notes |
| --- | --- | --- | --- |
| d-SEAMS (2020) | doi:10.1021/acs.jcim.0c00031 | 9 (Crossref) / 12 (OpenAlex) | paper |
| Confined Topology (2020) | doi:10.1039/C9CP04902A | 7 (Crossref) / 7 (OpenAlex) | paper |
| Topological Unit Matching (2021) | doi:10.1063/5.0046419 | 2 (Crossref) / 2 (OpenAlex) | paper |
| d-SEAMS 2.0 Reproducibility Archive | doi:10.5281/zenodo.21967327 | 504 unique downloads | 2,885 unique views (2026) |

## Documentation Traffic {#documentation-traffic}

Documentation pages on `docs.dseams.info` use cookieless, privacy-respecting [Antics](https://antics.turtletech.us/) analytics. View the live read-only public dashboard: [Antics public dashboard](https://antics.turtletech.us/share/fa6f4f2e-c673-4eb2-9f53-989dc1b38352).

| Metric (30d snapshot) | Count |
| --- | --- |
| Visitor-days | 1,541 |
| Pageviews | 18,635 |

| Top Documentation Pages | Visitor-days | Pageviews |
| --- | --- | --- |
| /user/tutorials | 295 | 4,577 |
| / | 129 | 1,450 |
| /user/interfaces | 60 | 1,328 |
| /user/howto | 322 | 989 |
| Crawler | 217 | 438 |

## Updating These Statistics {#updating-these-statistics}

This page and `docs/source/_static/stats.json` are regenerated automatically each week by `.github/workflows/update_stats.yml` using `TurtleTech-ehf/meerkat`.
Last updated: **2026-12-17T00:25:47Z**.
