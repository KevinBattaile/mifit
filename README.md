MIFit is a cross-platform interactive graphics application for molecular modeling, fitting, and
refinement of protein structures from x-ray crystallography.

MIFit has the following features:
  * Easy to navigate and manipulate multiple structures and maps.
  * Improvements in graphics rendering performance.
  * Customizable jobs menu for interfacing with MIExpert or your own scripts and automated systems.
  * Developed with Qt 6 (http://www.qt.io).
  * Cross platform – supports Linux and MacOS.  Building on Windows should be possible.

![Screenshot](https://raw.githubusercontent.com/mifit/wiki/master/images/image95.png)

## News

### December 2026

Release v2026.12 adds live MolProbity validation, real-space refinement, and Phenix integration.

**Phenix XML-RPC integration (`mifit-phenix`)**
  * MIFit runs an XML-RPC viewer server that Phenix can drive, and the `mifit-phenix` launcher starts it.
  * In Phenix, set `Preferences -> Graphics -> Full path to Coot` to `<prefix>/bin/mifit-phenix`.
    Refined coordinates and maps then load automatically in MIFit, and the view recenters on
    validation outliers.

**Live MolProbity contact and clash overlays**
  * `Live MolProbity Contacts` shows all-atom contact dots and clash spikes around the current view.
  * `MolProbity Clashes Only` hides everything except clashes.
  * `Scan Full-Model Clashes` scans the whole model for clashes.
  * Requires `reduce` and `probe` on your `$PATH`.
  * Clash spikes and contact dots are drawn without `glLineWidth`/`glPointSize`, fixing OpenGL
    error 1281 (`GL_INVALID_VALUE`) on Core Profile contexts.

**Real-space refinement and validation**
  * Step-Refine is configurable, with a viewport follow delay and a fast batch mode.
  * Coot-style interactive real-space refinement and geometry regularization use pseudospline map gradients.
  * The Ramachandran plot uses Top8000 contours (General, Gly, Trans-Pro, Cis-Pro, Pre-Pro, Ile/Val)
    with bilinear grid interpolation, peptide bond checks, and Glycine picking.
  * A bundled CCP4 monomer library and Top8000 rotamer dictionaries are included, with automatic
    matching of the hydrogen level.

**Map, MTZ and viewport improvements**
  * BUSTER/Rhofit visualization through the `visualise-geometry-mifit` launcher and an
    outlier browser for BUSTER and MolProbity results.
  * MTZ column labels from PHENIX, BUSTER and REFMAC are recognized automatically.
  * Map grid sampling tiers are now {2.9, 5.0, 6.0} and contour lines are antialiased.
  * Qt 6 text rendering is restored in the plot windows.
  * File dialogs honor the current working directory and sidebar, and the Navigator reset and
    ribbon color are fixed.
  * The `mifit` launcher resolves symlinks.

### November 2026

Modernized release (v2026.11): ported MIFit to Qt 6 and CMake/Ninja, added gemmi-back mmCIF support,
resored the local-socket scripting IPC server, added Conda/RPATH zero-activation deployment and
added native MacOS Apple Silicon support. Pair with the matching v2026.11 release of MIExpert (ported
to Python 3 and PyQt6).

### March 2015

Project moved to GitHub because Google Code is shutting down.

### October 2010
MIFit 2010.10 is available for download. See [Releases](https://github.com/mifit/mifit/releases).
You may build MIFit yourself from the source distribution (see the enclosed README.txt), or
download the Windows installer or Linux binaries archive.

MIExpert is now distributed as a separate package. Although it can be used separately, MIExpert
is designed to be used with MIFit. To use MIExpert with MIFit, run MIFit and open the
MIExpert/setupJobMenu.py file. The setupJobMenu.py script will configure the Job menu in MIFit.
Note: MIExpert scripts require [PyQt](http://www.riverbankcomputing.co.uk/software/pyqt/intro)
in order to run from MIFit.


