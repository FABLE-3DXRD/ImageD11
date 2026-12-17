=======================
ImageD11 Documentation
=======================

ImageD11 is a Python package for identifying individual grains in spotty area
detector X-ray diffraction images. It provides tools for peak searching,
detector geometry calibration, indexing, unit-cell and orientation refinement,
and 3DXRD / scanning 3DXRD grain mapping.

- Processing workflows live as Jupyter notebooks in ``ImageD11/nbGui``
  (see :doc:`workflows`).
- Short technical notes on strain, geometry and twinning live in ``docs/*.ipynb``
  (see :doc:`notes`).
- IPF colour mapping documentation is in :doc:`ipf_colors`.
- General installation and project overview are in :doc:`readme` and
  :doc:`installation`.
- Compiled C extensions live in ``c2ImageD11``
  (https://fable-3dxrd.github.io/c2ImageD11/) and ``bslz4_to_sparse``
  (see :doc:`compiled`).

.. toctree::
   :maxdepth: 1
   :titlesonly:

   readme
   installation
   workflows
   notes
   ipf_colors
   historical/index
   api/modules
   compiled

Indices and tables
==================

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
