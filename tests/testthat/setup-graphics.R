# Draw plots on a null device, so that no Rplots.pdf is written into the test
# folder (which can be read-only in an installed-package check).
grDevices::pdf(NULL)
