# Current-view PNG export

Press `e` in rfplot to export the current zoom, contrast, color map,
peak-preservation setting, axes, selection and satellite overlay state.
Toggle overlays with `p` before exporting if desired. The PNG is written
beside the observation files, using the input prefix, first and last visible
integration UTC timestamps and displayed centre frequency in MHz. Existing
filenames receive a numeric suffix to avoid overwriting previous exports.
The interactive window remains open. Export uses the existing PGPLOT PNG
device and renders at its own viewport resolution, not screen resolution.

After pressing `e`, select a size in the launching terminal: current window,
1920x1080, 2560x1440, 3840x2160 (default), 3440x1440, 3000x2000,
2000x2000, or custom width and height (256–8192 pixels per axis).
Press Enter for UHD or enter 0 to cancel. The menu replaces the former
STRF_PNG_WIDTH and STRF_PNG_ASPECT settings. The requested dimensions are
passed to the PGPLOT PNG driver via PGPLOT_PNG_WIDTH and PGPLOT_PNG_HEIGHT.
Actual pixel dimensions depend on the installed driver; verify the PNG output.
The export uses the existing axis annotations and a PGPLOT roman font.
No source spectrogram data is changed.
