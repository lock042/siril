#
# Siril Tests
#

# Criterion based unit-tests
if criterion_dep.found()
     sorting_exec = executable('sorting',
                               'sorting.c',
                               dependencies : [siril_dep, criterion_dep],
                               link_args : siril_link_arg,
                               c_args : siril_c_flag,
                               cpp_args : siril_cpp_flag)

     test('sorting', sorting_exec)

     stacking_exec = executable('stacking_blocks_test',
                                'stacking_blocks_test.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : siril_link_arg,
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)

     test('stacking_blocks_test', stacking_exec)

     date_exec = executable('siril_date_test',
                            'siril_date_test.c',
                            dependencies : [siril_dep, criterion_dep],
                            link_args : siril_link_arg,
                            c_args : siril_c_flag,
                            cpp_args : siril_cpp_flag)

     test('siril_date_test', date_exec)

     world_cs_exec = executable('siril_world_cs_test',
                                'siril_world_cs_test.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : siril_link_arg,
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)

     test('siril_world_cs_test', world_cs_exec)


     kombat_exec = executable('kombat_test',
                              'kombat_test.c',
                              dependencies : [siril_dep, criterion_dep],
                              link_args : siril_link_arg,
                              c_args : siril_c_flag,
                              cpp_args : siril_cpp_flag)

     test('kombat_test', kombat_exec)

     imoper_exec = executable('imoper_test',
                              'imoper_test.c',
                              dependencies : [siril_dep, criterion_dep],
                              link_args : siril_link_arg,
                              c_args : siril_c_flag,
                              cpp_args : siril_cpp_flag)

     test('imoper_test', imoper_exec, suite: 'arithmetic')

     fits_region_exec = executable('fits_region_test',
                                   'fits_region_test.c',
                                   dependencies : [siril_dep, criterion_dep],
                                   link_args : siril_link_arg,
                                   c_args : siril_c_flag,
                                   cpp_args : siril_cpp_flag)

     test('fits_region_test', fits_region_exec, suite: 'flis')

     pixel_hash_exec = executable('pixel_hash_test',
                                  'pixel_hash_test.c',
                                  dependencies : [siril_dep, criterion_dep],
                                  link_args : siril_link_arg,
                                  c_args : siril_c_flag,
                                  cpp_args : siril_cpp_flag)

     test('pixel_hash_test', pixel_hash_exec, suite: 'flis')

     roi_halo_exec = executable('roi_halo_test',
                                'roi_halo_test.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : siril_link_arg,
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)

     test('roi_halo_test', roi_halo_exec, suite: 'flis')

     soper_exec = executable('soper_test',
                             'soper_test.c',
                             dependencies : [siril_dep, criterion_dep],
                             link_args : siril_link_arg,
                             c_args : siril_c_flag,
                             cpp_args : siril_cpp_flag)

     test('soper_test', soper_exec, suite: 'arithmetic')

     nde_history_exec = executable('test_nde_history',
                                   'test_nde_history.c',
                                   dependencies : [siril_dep, criterion_dep],
                                   link_args : siril_link_arg,
                                   c_args : siril_c_flag,
                                   cpp_args : siril_cpp_flag)

     test('test_nde_history', nde_history_exec)

     op_descriptor_exec = executable('test_op_descriptor',
                                     'test_op_descriptor.c',
                                     dependencies : [siril_dep, criterion_dep],
                                     link_args : siril_link_arg,
                                     c_args : siril_c_flag,
                                     cpp_args : siril_cpp_flag)

     test('test_op_descriptor', op_descriptor_exec)

     nde_serializers_exec = executable('test_nde_serializers',
                                       'test_nde_serializers.c',
                                       dependencies : [siril_dep, criterion_dep],
                                       link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                       c_args : siril_c_flag,
                                       cpp_args : siril_cpp_flag)

     test('test_nde_serializers', nde_serializers_exec)

     wavelet_denoise_exec = executable('wavelet_denoise_test',
                                       'wavelet_denoise_test.c',
                                       dependencies : [siril_dep, criterion_dep],
                                       link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                       c_args : siril_c_flag,
                                       cpp_args : siril_cpp_flag)

     test('wavelet_denoise_test', wavelet_denoise_exec, suite: 'science')

     wave_path_exec = executable('test_wave_path',
                                 'test_wave_path.c',
                                 dependencies : [siril_dep, criterion_dep],
                                 link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                 c_args : siril_c_flag,
                                 cpp_args : siril_cpp_flag)

     test('test_wave_path', wave_path_exec, suite: 'science')

     stretch_exec = executable('stretch_test',
                                       'stretch_test.c',
                                       dependencies : [siril_dep, criterion_dep],
                                       link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                       c_args : siril_c_flag,
                                       cpp_args : siril_cpp_flag)

     test('stretch_test', stretch_exec, suite: 'science')

     # its cases of the spcc command look at the job instead of running it
     spcc_job_link_arg = platform_linux ? ['-Wl,--wrap=start_in_new_thread'] : []
     photometry_exec = executable('photometry_test',
                                  'photometry_test.c',
                                  dependencies : [siril_dep, criterion_dep],
                                  link_args : [siril_link_arg, spcc_job_link_arg],
                                  c_args : siril_c_flag,
                                  cpp_args : siril_cpp_flag)

     test('photometry_test', photometry_exec, suite: 'science')

     rejection_exec = executable('rejection_test',
                                 'rejection_test.c',
                                 dependencies : [siril_dep, criterion_dep],
                                 link_args : siril_link_arg,
                                 c_args : siril_c_flag,
                                 cpp_args : siril_cpp_flag)

     test('rejection_test', rejection_exec, suite: 'arithmetic')

     internal_sequence_exec = executable('internal_sequence_test',
                                         'internal_sequence_test.c',
                                         dependencies : [siril_dep, criterion_dep],
                                         link_args : siril_link_arg,
                                         c_args : siril_c_flag,
                                         cpp_args : siril_cpp_flag)

     test('internal_sequence_test', internal_sequence_exec)

     ser_exec = executable('ser_test',
                           'ser_test.c',
                           dependencies : [siril_dep, criterion_dep],
                           link_args : siril_link_arg,
                           c_args : siril_c_flag,
                           cpp_args : siril_cpp_flag)

     test('ser_test', ser_exec)

     healpix_cat_exec = executable('healpix_cat_test',
                                   'healpix_cat_test.c',
                                   dependencies : [siril_dep, criterion_dep],
                                   link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                   c_args : siril_c_flag,
                                   cpp_args : siril_cpp_flag)

     test('healpix_cat_test', healpix_cat_exec)

     siril_spawn_test_exec = executable('siril_spawn_test',
                                        'siril_spawn_test.c',
                                        dependencies : [siril_dep, criterion_dep],
                                        link_args : siril_link_arg,
                                        c_args : siril_c_flag,
                                        cpp_args : siril_cpp_flag)

     test('siril_spawn_test', siril_spawn_test_exec)

     # MPP unit tests — synthetic / generated data only. Tests that compared
     # against the PSS Python reference oracle (which lives outside this
     # repo) have been removed; everything still here either builds its own
     # fixture in-process or asserts pure-math invariants. No env vars
     # required.
     foreach t : ['mpp_rank_test', 'mpp_align_test', 'mpp_ap_test',
                  'mpp_shift_test', 'mpp_stack_test',
                  'mpp_pipeline_test']
         mpp_exec = executable(t,
                               t + '.cpp',
                               dependencies : [siril_dep, criterion_dep],
                               link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                               c_args : siril_c_flag,
                               cpp_args : siril_cpp_flag)
         test(t, mpp_exec, suite: 'mpp')
     endforeach

     mpp_sidecar_exec = executable('mpp_sidecar_test',
                                   'mpp_sidecar_test.c',
                                   dependencies : [siril_dep, criterion_dep],
                                   link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                   c_args : siril_c_flag,
                                   cpp_args : siril_cpp_flag)

     test('mpp_sidecar_test', mpp_sidecar_exec, suite: 'mpp')

     homography_exec = executable('homography_test',
                                  'homography_test.c',
                                  dependencies : [siril_dep, criterion_dep],
                                  link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                  c_args : siril_c_flag,
                                  cpp_args : siril_cpp_flag)

     test('homography_test', homography_exec, suite: 'arithmetic')

     gps_exec = executable('qhy_gps_test',
                           ['qhy_gps_test.c', 'download_files.c'],
                           dependencies : [siril_dep, criterion_dep],
                           link_args : siril_link_arg,
                           c_args : siril_c_flag,
                           cpp_args : siril_cpp_flag)

     test('qhy_gps_test', gps_exec)

     cfa_geometry_exec = executable('cfa_geometry_test',
                           'cfa_geometry_test.c',
                           dependencies : [siril_dep, criterion_dep],
                           link_args : siril_link_arg,
                           c_args : siril_c_flag,
                           cpp_args : siril_cpp_flag)

     test('cfa_geometry_test', cfa_geometry_exec)

     undo_exec = executable('undo_test',
                           'undo_test.c',
                           dependencies : [siril_dep, criterion_dep],
                           link_args : siril_link_arg,
                           c_args : siril_c_flag,
                           cpp_args : siril_cpp_flag)

     test('undo_test', undo_exec)

     image_lifetime_exec = executable('test_image_lifetime',
                           'test_image_lifetime.c',
                           dependencies : [siril_dep, criterion_dep],
                           link_args : siril_link_arg,
                           c_args : siril_c_flag,
                           cpp_args : siril_cpp_flag)

     test('test_image_lifetime', image_lifetime_exec, suite: 'flis')

     flis_sequence_exec = executable('test_flis_sequence',
                           'test_flis_sequence.c',
                           dependencies : [siril_dep, criterion_dep],
                           link_args : siril_link_arg,
                           c_args : siril_c_flag,
                           cpp_args : siril_cpp_flag)

     test('test_flis_sequence', flis_sequence_exec, suite: 'flis')

     if host_machine.system() != 'windows'
          python_protocol_exec = executable('python_protocol_test',
                           'python_protocol_test.c',
                           dependencies : [siril_dep, criterion_dep],
                           link_args : siril_link_arg,
                           c_args : siril_c_flag,
                           cpp_args : siril_cpp_flag)

          test('python_protocol_test', python_protocol_exec)
     endif

     streaks_exec = executable('streaks_test',
                           ['streaks_test.c', 'download_files.c'],
                           dependencies : [siril_dep, criterion_dep],
                           link_args : siril_link_arg,
                           c_args : siril_c_flag,
                           cpp_args : siril_cpp_flag)

     test('streaks_test', streaks_exec)

     banding_exec = executable('unbanding_test',
                           ['unbanding_test.c', 'download_files.c'],
                           dependencies : [siril_dep, criterion_dep],
                           link_args : siril_link_arg,
                           c_args : siril_c_flag,
                           cpp_args : siril_cpp_flag)

     test('unbanding_test', banding_exec)


     harmonize_img_t_exec = executable('harmonize_img_t_test',
                                       'harmonize_img_t_test.cpp',
                                       dependencies : [siril_dep, criterion_dep],
                                       link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                       c_args : siril_c_flag,
                                       cpp_args : siril_cpp_flag)

     test('harmonize_img_t_test', harmonize_img_t_exec, suite: 'harmonize')

     deconvolution_exec = executable('deconvolution_test',
                                     'deconvolution_test.cpp',
                                     dependencies : [siril_dep, criterion_dep],
                                     link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                     c_args : siril_c_flag,
                                     cpp_args : siril_cpp_flag)

     test('deconvolution_test', deconvolution_exec, timeout: 120)

     da3d_dft_perf_exec = executable('da3d_dft_perf',
                                     'da3d_dft_perf.cpp',
                                     dependencies : [siril_dep, criterion_dep],
                                     link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                     c_args : siril_c_flag,
                                     cpp_args : siril_cpp_flag)

     test('da3d_dft_perf', da3d_dft_perf_exec, suite: 'perfs', protocol: 'exitcode', is_parallel : false)

     fits_scaling_exec = executable('fits_scaling_test',
                                    'fits_scaling_test.c',
                                    dependencies : [siril_dep, criterion_dep],
                                    link_args : siril_link_arg,
                                    c_args : siril_c_flag,
                                    cpp_args : siril_cpp_flag)

     test('fits_scaling_test', fits_scaling_exec)

     # ----- FLIS tests -----
     test_flis_lifecycle_exec = executable('test_flis_lifecycle',
                                'test_flis_lifecycle.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_lifecycle', test_flis_lifecycle_exec, suite: 'flis')

     test_flis_roundtrip_exec = executable('test_flis_roundtrip',
                                'test_flis_roundtrip.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_roundtrip', test_flis_roundtrip_exec, suite: 'flis')

     test_flis_geometry_exec = executable('test_flis_geometry',
                                'test_flis_geometry.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_geometry', test_flis_geometry_exec, suite: 'flis')

     test_flis_geometry_ops_exec = executable('test_flis_geometry_ops',
                                'test_flis_geometry_ops.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_geometry_ops', test_flis_geometry_ops_exec, suite: 'flis')

     test_flis_mask_route_exec = executable('test_flis_mask_route',
                                'test_flis_mask_route.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_mask_route', test_flis_mask_route_exec, suite: 'flis')

     test_flis_layers_match_exec = executable('test_flis_layers_match',
                                'test_flis_layers_match.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_layers_match', test_flis_layers_match_exec, suite: 'flis')

     test_flis_register_layers_exec = executable('test_flis_register_layers',
                                'test_flis_register_layers.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_register_layers', test_flis_register_layers_exec, suite: 'flis')

     test_flis_register_nde_exec = executable('test_flis_register_nde',
                                'test_flis_register_nde.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_register_nde', test_flis_register_nde_exec, suite: 'flis')

     test_flis_register_colour_exec = executable('test_flis_register_colour',
                                'test_flis_register_colour.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_register_colour', test_flis_register_colour_exec, suite: 'flis')

     test_flis_register_colour_more_exec = executable('test_flis_register_colour_more',
                                'test_flis_register_colour_more.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_register_colour_more', test_flis_register_colour_more_exec, suite: 'flis')

     test_flis_colour_rules_exec = executable('test_flis_colour_rules',
                                'test_flis_colour_rules.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_colour_rules', test_flis_colour_rules_exec, suite: 'flis')

     test_flis_merge_picture_exec = executable('test_flis_merge_picture',
                                'test_flis_merge_picture.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_merge_picture', test_flis_merge_picture_exec, suite: 'flis')

     test_flis_panel_functions_exec = executable('test_flis_panel_functions',
                                'test_flis_panel_functions.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_panel_functions', test_flis_panel_functions_exec, suite: 'flis')

     test_flis_interplay_exec = executable('test_flis_interplay',
                                'test_flis_interplay.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_interplay', test_flis_interplay_exec, suite: 'flis', timeout: 240)

     test_flis_canvas_exec = executable('test_flis_canvas',
                                'test_flis_canvas.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_canvas', test_flis_canvas_exec, suite: 'flis')

     test_flis_canvas_cmd_exec = executable('test_flis_canvas_cmd',
                                'test_flis_canvas_cmd.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_canvas_cmd', test_flis_canvas_cmd_exec, suite: 'flis')

     test_flis_sparse_exec = executable('test_flis_sparse',
                                'test_flis_sparse.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_sparse', test_flis_sparse_exec, suite: 'flis')

     test_flis_stress_exec = executable('test_flis_stress',
                                'test_flis_stress.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_stress', test_flis_stress_exec, suite: 'flis')

     test_display_remap_exec = executable('test_display_remap',
                                'test_display_remap.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_display_remap', test_display_remap_exec, suite: 'flis')

     test_flis_compose_exec = executable('test_flis_compose',
                                'test_flis_compose.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_compose', test_flis_compose_exec, suite: 'flis')

     test_flis_flatten_exec = executable('test_flis_flatten',
                                'test_flis_flatten.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_flatten', test_flis_flatten_exec, suite: 'flis')

     test_nde_snapstore_exec = executable('test_nde_snapstore',
                                'test_nde_snapstore.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_nde_snapstore', test_nde_snapstore_exec, suite: 'flis')

     test_nde_swapdir_exec = executable('test_nde_swapdir',
                                'test_nde_swapdir.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_nde_swapdir', test_nde_swapdir_exec, suite: 'flis')

     test_nde_graph_exec = executable('test_nde_graph',
                                'test_nde_graph.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_nde_graph', test_nde_graph_exec, suite: 'flis')

     test_nde_op_class_exec = executable('test_nde_op_class',
                                'test_nde_op_class.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_nde_op_class', test_nde_op_class_exec, suite: 'flis')

     test_nde_composite_exec = executable('test_nde_composite',
                                'test_nde_composite.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_nde_composite', test_nde_composite_exec, suite: 'flis')

     test_nde_merge_masks_exec = executable('test_nde_merge_masks',
                                'test_nde_merge_masks.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_nde_merge_masks', test_nde_merge_masks_exec, suite: 'flis', args: ['-j2'], timeout: 240)

     test_nde_retention_exec = executable('test_nde_retention',
                                'test_nde_retention.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_nde_retention', test_nde_retention_exec, suite: 'flis')

     test_nde_compositing_exec = executable('test_nde_compositing',
                                'test_nde_compositing.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_nde_compositing', test_nde_compositing_exec, suite: 'flis')

     test_nde_replay_exec = executable('test_nde_replay',
                                'test_nde_replay.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_nde_replay', test_nde_replay_exec, suite: 'flis',
          args: ['--filter', 'nde_replay/*'])
     test('test_nde_replay_deconvolution', test_nde_replay_exec, suite: 'flis',
          args: ['--filter', 'nde_replay_deconvolution/*'])

     test_nde_from_scratch_exec = executable('test_nde_from_scratch',
                                'test_nde_from_scratch.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     foreach suite : ['mask_used_twice', 'derived_mask', 'geometry_after_mask', 'register',
                      'calibration', 'rgbalign', 'unrecorded']
          test('test_nde_from_scratch_' + suite, test_nde_from_scratch_exec, suite: 'flis',
               args: ['--filter', 'nde_scratch_' + suite + '/*', '-j2'], timeout: 180)
     endforeach

     test_nde_history_edits_exec = executable('test_nde_history_edits',
                                'test_nde_history_edits.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     foreach suite : ['canvas', 'registration', 'header', 'mask_deleted', 'barrier', 'mask_file',
                      'size_before_mask', 'star_settings', 'repeatable', 'operands', 'autostretch',
                      'range', 'listing', 'reasons', 'replay_check']
          test('test_nde_history_edits_' + suite, test_nde_history_edits_exec, suite: 'flis',
               args: ['--filter', 'nde_edits_' + suite + '/*', '-j2'], timeout: 180)
     endforeach

     test_nde_preferences_exec = executable('test_nde_preferences',
                                'test_nde_preferences.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_nde_preferences', test_nde_preferences_exec, suite: 'flis', args: ['-j2'], timeout: 300)

     test_icc_blackpoint_exec = executable('test_icc_blackpoint',
                                'test_icc_blackpoint.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_icc_blackpoint', test_icc_blackpoint_exec, suite: 'flis', args: ['-j2'], timeout: 120)

     test_undone_binning_exec = executable('test_undone_binning',
                                'test_undone_binning.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_undone_binning', test_undone_binning_exec, suite: 'flis', args: ['-j2'], timeout: 180)

     test_rgb_align_undo_exec = executable('test_rgb_align_undo',
                                'test_rgb_align_undo.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_rgb_align_undo', test_rgb_align_undo_exec, suite: 'flis', args: ['-j2'], timeout: 400)

     test_opencv_failure_exec = executable('test_opencv_failure',
                                'test_opencv_failure.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_opencv_failure', test_opencv_failure_exec, suite: 'flis', args: ['-j2'], timeout: 120)

     test_history_cards_exec = executable('test_history_cards',
                                'test_history_cards.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_history_cards', test_history_cards_exec, suite: 'flis', args: ['-j2'], timeout: 300)

     test_document_memory_exec = executable('test_document_memory',
                                'test_document_memory.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_document_memory', test_document_memory_exec, suite: 'flis', args: ['-j2'], timeout: 300)

     test_merge_w3c_exec = executable('test_merge_w3c',
                                'test_merge_w3c.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_merge_w3c', test_merge_w3c_exec, suite: 'flis', args: ['-j2'], timeout: 180)

     test_operand_paths_exec = executable('test_operand_paths',
                                'test_operand_paths.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_operand_paths', test_operand_paths_exec, suite: 'flis', args: ['-j2'], timeout: 300)

     test_script_steps_exec = executable('test_script_steps',
                                'test_script_steps.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_script_steps', test_script_steps_exec, suite: 'flis', args: ['-j2'], timeout: 120)

     test_flis_bytes_exec = executable('test_flis_bytes',
                                'test_flis_bytes.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_bytes', test_flis_bytes_exec, suite: 'flis', args: ['-j2'], timeout: 240)

     test_flis_bytes_history_exec = executable('test_flis_bytes_history',
                                'test_flis_bytes_history.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_bytes_history', test_flis_bytes_history_exec, suite: 'flis', args: ['-j2'], timeout: 240)

     test_flis_bytes_operand_exec = executable('test_flis_bytes_operand',
                                'test_flis_bytes_operand.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_bytes_operand', test_flis_bytes_operand_exec, suite: 'flis', args: ['-j2'], timeout: 240)

     test_flis_duplicate_mask_exec = executable('test_flis_duplicate_mask',
                                'test_flis_duplicate_mask.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_duplicate_mask', test_flis_duplicate_mask_exec, suite: 'flis', args: ['-j2'], timeout: 240)

     test_flis_duplicate_history_exec = executable('test_flis_duplicate_history',
                                'test_flis_duplicate_history.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_duplicate_history', test_flis_duplicate_history_exec, suite: 'flis', args: ['-j2'], timeout: 240)

     test_flis_duplicate_follow_exec = executable('test_flis_duplicate_follow',
                                'test_flis_duplicate_follow.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_duplicate_follow', test_flis_duplicate_follow_exec, suite: 'flis', args: ['-j2'], timeout: 240)

     test_history_sequences_exec = executable('test_history_sequences',
                                'test_history_sequences.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : siril_link_arg,
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_history_sequences', test_history_sequences_exec, suite: 'flis', args: ['-j2'], timeout: 120)

     test_history_no_memory_exec = executable('test_history_no_memory',
                                'test_history_no_memory.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : siril_link_arg,
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_history_no_memory', test_history_no_memory_exec, suite: 'flis', args: ['-j2'], timeout: 120)

     test_flis_duplicate_no_space_exec = executable('test_flis_duplicate_no_space',
                                'test_flis_duplicate_no_space.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_duplicate_no_space', test_flis_duplicate_no_space_exec, suite: 'flis', args: ['-j2'], timeout: 240)

     test_storage_refused_exec = executable('test_storage_refused',
                                'test_storage_refused.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_storage_refused', test_storage_refused_exec, suite: 'flis', args: ['-j2'], timeout: 240)

     test_plain_cards_exec = executable('test_plain_cards',
                                'test_plain_cards.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_plain_cards', test_plain_cards_exec, suite: 'flis', args: ['-j2'], timeout: 120)

     test_plain_headless_exec = executable('test_plain_headless',
                                'test_plain_headless.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_plain_headless', test_plain_headless_exec, suite: 'flis', args: ['-j2'], timeout: 120)

     test_plain_files_exec = executable('test_plain_files',
                                'test_plain_files.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_plain_files', test_plain_files_exec, suite: 'flis', args: ['-j2'], timeout: 120)

     test_waiting_commands_exec = executable('test_waiting_commands',
                                'test_waiting_commands.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_waiting_commands', test_waiting_commands_exec, suite: 'flis', args: ['-j2'], timeout: 120)

     test_plain_later_exec = executable('test_plain_later',
                                'test_plain_later.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_plain_later', test_plain_later_exec, suite: 'flis', args: ['-j2'], timeout: 120)

     test_mask_steps_exec = executable('test_mask_steps',
                                'test_mask_steps.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_mask_steps', test_mask_steps_exec, suite: 'flis', args: ['-j2'], timeout: 240)

     test_icc_in_file_exec = executable('test_icc_in_file',
                                'test_icc_in_file.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_icc_in_file', test_icc_in_file_exec, suite: 'flis', args: ['-j2'], timeout: 240)

     test_arith_depth_exec = executable('test_arith_depth',
                                'test_arith_depth.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_arith_depth', test_arith_depth_exec, suite: 'flis', args: ['-j2'], timeout: 240)

     test_undo_no_space_exec = executable('test_undo_no_space',
                                'test_undo_no_space.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_undo_no_space', test_undo_no_space_exec, suite: 'flis', args: ['-j2'], timeout: 240)

     test_layer_mask_edits_exec = executable('test_layer_mask_edits',
                                'test_layer_mask_edits.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_layer_mask_edits', test_layer_mask_edits_exec, suite: 'flis', args: ['-j2'], timeout: 240)

     test_script_pixels_exec = executable('test_script_pixels',
                                'test_script_pixels.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_script_pixels', test_script_pixels_exec, suite: 'flis', args: ['-j2'], timeout: 240)

     test_merge_while_busy_exec = executable('test_merge_while_busy',
                                'test_merge_while_busy.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_merge_while_busy', test_merge_while_busy_exec, suite: 'flis', args: ['-j2'], timeout: 240)

     test_operation_target_exec = executable('test_operation_target',
                                'test_operation_target.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_operation_target', test_operation_target_exec, suite: 'flis', args: ['-j2'], timeout: 240)

     test_command_values_exec = executable('test_command_values',
                                'test_command_values.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_command_values', test_command_values_exec, suite: 'flis', args: ['-j2'], timeout: 240)

     test_nde_batches_together_exec = executable('test_nde_batches_together',
                                'test_nde_batches_together.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_nde_batches_together', test_nde_batches_together_exec, suite: 'flis', args: ['-j2'], timeout: 120)

     test_python_lock_exec = executable('test_python_lock',
                                'test_python_lock.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_python_lock', test_python_lock_exec, suite: 'flis', args: ['-j2'])

     test_python_lock_scripts_exec = executable('test_python_lock_scripts',
                                'test_python_lock_scripts.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_python_lock_scripts', test_python_lock_scripts_exec, suite: 'flis', args: ['-j2'])

     test_nde_storage_exec = executable('test_nde_storage',
                                'test_nde_storage.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     foreach suite : ['storage', 'storage_cost', 'maskjob', 'maskjob_cost', 'maskpin', 'maskpin_cost']
          test('test_nde_' + suite, test_nde_storage_exec, suite: 'flis',
               args: ['--filter', 'nde_' + suite + '/*', '-j2'], timeout: 240)
     endforeach

     test_flis_pixhash_exec = executable('test_flis_pixhash',
                                'test_flis_pixhash.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_pixhash', test_flis_pixhash_exec, suite: 'flis')

     test_nde_conductor_exec = executable('test_nde_conductor',
                                'test_nde_conductor.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_nde_conductor', test_nde_conductor_exec, suite: 'flis')

     test_nde_script_scope_exec = executable('test_nde_script_scope',
                                'test_nde_script_scope.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_nde_script_scope', test_nde_script_scope_exec, suite: 'flis')

     test_nde_script_steps_exec = executable('test_nde_script_steps',
                                'test_nde_script_steps.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_nde_script_steps', test_nde_script_steps_exec, suite: 'flis')

     if host_machine.system() != 'windows'
          test_nde_scripts_together_exec = executable('test_nde_scripts_together',
                                'test_nde_scripts_together.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
          test('test_nde_scripts_together', test_nde_scripts_together_exec, suite: 'flis', timeout: 600)
     endif

     test_nde_tier_c_exec = executable('test_nde_tier_c',
                                'test_nde_tier_c.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_nde_tier_c', test_nde_tier_c_exec, suite: 'flis')

     test_nde_checkpoint_exec = executable('test_nde_checkpoint',
                                'test_nde_checkpoint.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_nde_checkpoint', test_nde_checkpoint_exec, suite: 'flis')

     test_nde_persist_exec = executable('test_nde_persist',
                                'test_nde_persist.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_nde_persist', test_nde_persist_exec, suite: 'flis')

     test_flis_files_exec = executable('test_flis_files',
                                'test_flis_files.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_files', test_flis_files_exec, suite: 'flis')

     test_nde_outputs_exec = executable('test_nde_outputs',
                                'test_nde_outputs.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_nde_outputs', test_nde_outputs_exec, suite: 'flis')

     test_flis_undo_exec = executable('test_flis_undo',
                                'test_flis_undo.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_undo', test_flis_undo_exec, suite: 'flis')

     test_undo_steps_exec = executable('test_undo_steps',
                                'test_undo_steps.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_undo_steps', test_undo_steps_exec, suite: 'flis', timeout: 120)

     test_flis_active_layer_exec = executable('test_flis_active_layer',
                                'test_flis_active_layer.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_active_layer', test_flis_active_layer_exec, suite: 'flis', timeout: 240)

     test_flis_worker_exec = executable('test_flis_worker',
                                'test_flis_worker.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_worker', test_flis_worker_exec, suite: 'flis')

     test_flis_cmd_exec = executable('test_flis_cmd',
                                'test_flis_cmd.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_cmd', test_flis_cmd_exec, suite: 'flis')

     test_flis_open_exec = executable('test_flis_open',
                                'test_flis_open.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_open', test_flis_open_exec, suite: 'flis')

     test_flis_gpu_compose_bake_exec = executable('test_flis_gpu_compose_bake',
                                'test_flis_gpu_compose_bake.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_gpu_compose_bake', test_flis_gpu_compose_bake_exec, suite: 'flis')

     if get_option('gtk')
       test_flis_gpu_compose_cache_exec = executable('test_flis_gpu_compose_cache',
                                'test_flis_gpu_compose_cache.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
       test('test_flis_gpu_compose_cache', test_flis_gpu_compose_cache_exec, suite: 'flis')
     endif

     test_flis_selection_exec = executable('test_flis_selection',
                                'test_flis_selection.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_selection', test_flis_selection_exec, suite: 'flis', timeout: 180)

     test_flis_damaged_exec = executable('test_flis_damaged',
                                'test_flis_damaged.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_damaged', test_flis_damaged_exec, suite: 'flis', timeout: 180)

     test_flis_typed_area_exec = executable('test_flis_typed_area',
                                'test_flis_typed_area.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_typed_area', test_flis_typed_area_exec, suite: 'flis', timeout: 180)

     test_flis_hidden_part_exec = executable('test_flis_hidden_part',
                                'test_flis_hidden_part.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_hidden_part', test_flis_hidden_part_exec, suite: 'flis', timeout: 180)

     test_plain_regressions_exec = executable('test_plain_regressions',
                                'test_plain_regressions.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_plain_regressions', test_plain_regressions_exec)

     test_plain_regressions_more_exec = executable('test_plain_regressions_more',
                                'test_plain_regressions_more.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_plain_regressions_more', test_plain_regressions_more_exec)

     fits_header_exec = executable('fits_header_test',
                                   'fits_header_test.c',
                                   dependencies : [siril_dep, criterion_dep],
                                   link_args : siril_link_arg,
                                   c_args : siril_c_flag,
                                   cpp_args : siril_cpp_flag)

     test('fits_header_test', fits_header_exec)

     test_icc_state_exec = executable('test_icc_state',
                                'test_icc_state.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_icc_state', test_icc_state_exec, suite: 'flis')

     unclip_exec = executable('unclip_test',
                              'unclip_test.c',
                              dependencies : [siril_dep, criterion_dep],
                              link_args : siril_link_arg,
                              c_args : siril_c_flag,
                              cpp_args : siril_cpp_flag)

     test('unclip_test', unclip_exec)

     # Performance testing
     sorting_perf_exec = executable('sorting_perf',
                                   'measure_sorting.c',
                                   dependencies : siril_dep,
                                   link_args : siril_link_arg,
                                   c_args : siril_c_flag,
                                   cpp_args : siril_cpp_flag)

     test('sorting_perf', sorting_perf_exec, suite: 'perfs', protocol: 'exitcode', is_parallel : false)

endif

