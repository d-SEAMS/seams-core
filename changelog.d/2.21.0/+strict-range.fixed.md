`seams --strict-input` fails a frame range that asks for a frame the file does
not have, and names the first one. Such a range ended with status 0, even over
a file that does not exist.
