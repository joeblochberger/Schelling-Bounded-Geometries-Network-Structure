"""Export the largest image on page 1 of a scanned PDF to PNG at native resolution; args: pdf, png."""

import sys

import pymupdf

with pymupdf.open(sys.argv[1]) as doc:
    page = doc[0]
    xref = max(page.get_images(full=True), key=lambda img: img[2] * img[3])[0]
    pix = pymupdf.Pixmap(doc, xref)
    pix.save(sys.argv[2])
    print(f"xref {xref}, {pix.width}x{pix.height}, channels {pix.n}, placed at {page.get_image_rects(xref)[0]}")
