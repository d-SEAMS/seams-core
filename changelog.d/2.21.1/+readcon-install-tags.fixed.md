An install of the runtime files has the readcon libraries on macOS. Meson gives
a `.dylib` that Cargo builds no install tag, so `meson install --tags runtime`
left them out, and a `pydseamslib` wheel built from the source could not load.
