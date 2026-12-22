The quickstart configures without `--wrap-mode=nofallback`, so Meson
builds the pinned rgsafemath and any other library that is not
installed. The old command stopped at the first one missing.
