`seams_path_nframes` and `seams_last_error` of the language interface
(`libseams_lang`) are deprecated. Use `seams_lang_path_nframes` and
`seams_lang_last_error`. `libseams` exports the former names too, and its
`seams_path_nframes` takes other arguments. A file that includes both headers
defines `SEAMS_LANG_DISABLE_DEPRECATED` before `seams_lang.h`.
