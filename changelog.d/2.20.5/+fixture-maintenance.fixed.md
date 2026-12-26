The release tests and `meson dist` start no automatic maintenance of git in
their temporary repositories. A repack in the background could write into
`.git` while the directory was being removed, and the removal then failed.
