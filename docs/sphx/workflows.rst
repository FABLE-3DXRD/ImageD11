=========
Workflows
=========

The processing workflows are Jupyter notebooks in ``ImageD11/nbGui``. They are
shown here as saved in git: the documentation build does not run them, so most
have no outputs.

Calibration
===========

- :doc:`powder_calib <nbgui/calibration/powder_calib>` -- Fit far-field geometry from a powder calibrant
- :doc:`silicon_calib <nbgui/calibration/silicon_calib>` -- Silicon single-crystal calibration (ID11 nanoscope)

Scanning 3DXRD (S3DXRD)
=======================

Segmentation and peak labelling
-------------------------------

- :doc:`0_segment_and_label <nbgui/S3DXRD/0_segment_and_label>` -- Dataset creation, segmentation and peak labelling
- :doc:`0_segment_frelon <nbgui/S3DXRD/0_segment_frelon>` -- Segmentation for Frelon detectors
- :doc:`0_segment_P21_data <nbgui/S3DXRD/0_segment_P21_data>` -- Import, segment and label P21.2 data

Tomographic route
-----------------

- :doc:`tomo_1_index <nbgui/S3DXRD/tomo_1_index>` -- Tomographic indexing
- :doc:`tomo_1_index_minor_phase <nbgui/S3DXRD/tomo_1_index_minor_phase>` -- Tomographic indexing (minor phase)
- :doc:`tomo_2_map <nbgui/S3DXRD/tomo_2_map>` -- Tomographic mapping
- :doc:`tomo_2_map_minor_phase <nbgui/S3DXRD/tomo_2_map_minor_phase>` -- Tomographic mapping (minor phase)
- :doc:`tomo_3_refinement <nbgui/S3DXRD/tomo_3_refinement>` -- Tomographic refinement

Point-by-point route
--------------------

- :doc:`pbp_1_indexing <nbgui/S3DXRD/pbp_1_indexing>` -- Point-by-point indexing
- :doc:`pbp_2_visualise <nbgui/S3DXRD/pbp_2_visualise>` -- Point-by-point map visualisation
- :doc:`pbp_3_refinement <nbgui/S3DXRD/pbp_3_refinement>` -- Point-by-point refinement
- :doc:`4_visualise <nbgui/S3DXRD/4_visualise>` -- Point-by-point refined map visualisation

Friedel pair route
------------------

- :doc:`friedel_1_index <nbgui/S3DXRD/friedel_1_index>` -- Friedel pair indexing
- :doc:`friedel_pair_map <nbgui/S3DXRD/friedel_pair_map>` -- Friedel pair mapping

Post-processing, layers and batch
---------------------------------

- :doc:`5_combine_phases <nbgui/S3DXRD/5_combine_phases>` -- Combine TensorMap phases
- :doc:`6_run_papermill <nbgui/S3DXRD/6_run_papermill>` -- Batch process multiple datasets with papermill
- :doc:`7_stack_layers <nbgui/S3DXRD/7_stack_layers>` -- Stack multiple scanning 3DXRD layers
- :doc:`8_merge_layers <nbgui/S3DXRD/8_merge_layers>` -- Merge grain labels between stacked layers
- :doc:`inspect_tensormap <nbgui/S3DXRD/inspect_tensormap>` -- Inspect TensorMap and make plots

Utilities and diagnostics
-------------------------

- :doc:`import_test_data <nbgui/S3DXRD/import_test_data>` -- Import test data
- :doc:`dsfix <nbgui/S3DXRD/dsfix>` -- Fix dataset paths
- :doc:`fit_y0 <nbgui/S3DXRD/fit_y0>` -- Fit rotation axis offset y0
- :doc:`fit_geometry_fpairs <nbgui/S3DXRD/fit_geometry_fpairs>` -- Fit the detector geometry and y0 with Friedel pairs
- :doc:`incorporate_strains <nbgui/S3DXRD/incorporate_strains>` -- Recompute B-matrix / incorporate strains
- :doc:`grain_strain_diagnostics <nbgui/S3DXRD/grain_strain_diagnostics>` -- Grain strain diagnostics
- :doc:`select_for_index_unknown <nbgui/S3DXRD/select_for_index_unknown>` -- Select peaks to index unknown secondary phases

Box-beam 3DXRD (TDXRD)
======================

Main route
----------

- :doc:`0_segment_frelon <nbgui/TDXRD/0_segment_frelon>` -- Segmentation for Frelon detectors
- :doc:`match_fpairs_3dxrd <nbgui/TDXRD/match_fpairs_3dxrd>` -- Friedel pairs, quadruplets, source positions and geometry update
- :doc:`1_index_default <nbgui/TDXRD/1_index_default>` -- Default indexing
- :doc:`1_index_friedel <nbgui/TDXRD/1_index_friedel>` -- Friedel pair indexing
- :doc:`1_index_grid <nbgui/TDXRD/1_index_grid>` -- Grid indexing
- :doc:`2_run_papermill <nbgui/TDXRD/2_run_papermill>` -- Batch process multiple datasets with papermill
- :doc:`3_merge_slices <nbgui/TDXRD/3_merge_slices>` -- Merge/stack box-beam 3DXRD layer scans

Use only if needed
------------------

- :doc:`1_3DXRD_refine_parameters <nbgui/TDXRD/use_only_if_needed/1_3DXRD_refine_parameters>` -- Refine geometry and detector parameters
- :doc:`3_look_at_peaks <nbgui/TDXRD/use_only_if_needed/3_look_at_peaks>` -- Inspect peaks

Other notebooks
===============

- :doc:`match_friedel_pairs_DEMO <nbgui/match_friedel_pairs_DEMO>` -- Friedel pair matching demo
- :doc:`plot3d <nbgui/plot3d>` -- 3D plotting
- :doc:`test_gui_fit <nbgui/test_gui_fit>` -- GUI fit test

.. toctree::
   :hidden:
   :titlesonly:
   :glob:

   nbgui/*
   nbgui/*/*
   nbgui/*/*/*
