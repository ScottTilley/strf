# Peak-preserving waterfall

`rfplot` starts with peak-preserving rendering enabled. Press Shift+M (uppercase M) to toggle between peak-preserving and legacy PGPLOT rendering. Press h for interactive help; `rfplot -h` also documents the toggle.

The renderer chooses output dimensions from the visible viewport. A lazy in-memory hierarchy of 8x8, 16x16 and larger aligned maximum tiles accelerates sufficiently compressed two-dimensional views. Partial tiles are evaluated exactly; nonfinite values are ignored. The cache adds at most about 2.1% of the original float array size and is released on exit. Allocation failure falls back to direct peak resampling or legacy rendering if output allocation fails. Initial cache construction can take time; acceleration depends on zoom and aspect ratio. Original samples, file formats and measurement algorithms are unchanged.

Regression: `gcc -O2 -Wall -Wextra tests/test_rfpeak_cache.c -lm -o /tmp/test_rfpeak_cache && /tmp/test_rfpeak_cache`.
