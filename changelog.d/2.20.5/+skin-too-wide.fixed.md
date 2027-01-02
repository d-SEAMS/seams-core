`nneigh::CutoffSkin::update` returned false, with an empty list, when the
candidates out to `cutoff + skin` were more pairs than a 32-bit offset counts,
although the list at `cutoff` could be built. It now builds that list directly,
and tries the wider one again in the next frame.
