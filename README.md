## WebORTEP

WebORTEP is an interactive, browser-based implementation of ORTEP-III for generating  thermal ellipsoid drawings from CIF files. It tries to support symmetry-aware molecular growth, disorder handling, interactive rotation, atom and bond editing, centroid representations, and SVG/EPS export.

WebORTEP uses the original [ORTEP-III](https://github.com/ornl-ndav/ortep) engine developed at Oak Ridge National Laboratory, translated from Fortran to C using f2c and compiled to WebAssembly using Emscripten. CIF-to-ORTEP instruction generation draws on CIFTEP/[CAIROTEP](https://sourceforge.net/projects/cairotep/), with space-group data derived from [Gemmi](https://github.com/project-gemmi/gemmi). Drawing conventions and element colors are informed by [ORTEP-3 for Windows](https://www.chem.gla.ac.uk/~louis/software/ortep/index.html) and [ortepsauce](https://github.com/Manuel-Saucedo-Chem/ORTEPSauce). It is entirely vibecoded by a chemist and there are likely many edge cases which have not been considered.

All processing takes place locally in the browser, which makes it particularly appropriate for unpublished X-ray data. This design means that it can be used directly from GitHub Pages hosted here: https://olefins.github.io/WebORTEP/ 
If you prefer to self-host simply place the files in a folder and use your favorite webserver. (for instance, python3 -m http.server 8000)

**Source provenance**

Modifications were introduced to both the original ORTEP-III Fortran code and the f2c-translated C code. The distributed engine is built from the modified C implementation. Modifications to the original ORTEP-III engine are primarily concerned with exposing internal atom and bond information, increasing internal array capacities, and enabling headless execution in a web browser.

Modifications directly affecting graphical output are limited principally to extension of the PostScript color palette, individual bond suppression, selective filtering of automatic bonds, and adaptations to PostScript page and pen-width handling.

The original algorithms for crystallographic symmetry, molecular growth, thermal ellipsoid construction, projection, bond geometry, and hidden-line elimination are retained. Wherever possible, additional WebORTEP functionality is implemented through the generation of existing native ORTEP instructions rather than modification of the underlying drawing algorithms to preserve a faithful ORTEP-III output.
