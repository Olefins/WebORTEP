## WebORTEP

WebORTEP is an interactive, browser-based implementation of ORTEP-III for generating  thermal ellipsoid drawings from CIF files. It tries to support symmetry-aware molecular growth, disorder handling, interactive rotation, atom and bond editing, centroid representations, and SVG/EPS export.

WebORTEP uses the original [ORTEP-III](https://github.com/ornl-ndav/ortep) engine developed at Oak Ridge National Laboratory, translated from Fortran to C using f2c and compiled to WebAssembly using Emscripten. CIF-to-ORTEP instruction generation draws on CIFTEP/CAIROTEP, with space-group data derived from Gemmi. Drawing conventions and element colors are informed by ORTEP-3 for Windows and ortepsauce. It is entirely vibecoded by a chemist and there are likely many edge cases which have not been considered.

All processing takes place locally in the browser. WebORTEP can be self-hosted as a static web application without server-side computational dependencies.
