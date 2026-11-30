`SEAMS_EH_STATIC` leaves `SEAMS_EH_API` empty on Windows so a single-module embedder keeps the exception class in the current module. libyodaLib keeps building with `SEAMS_EH_EXPORT`.
