#
# Siril Tests
#

# Criterion based unit-tests
if criterion_dep.found()
     # For all tests: the images are too small for more threads, and several
     # programs run at the same time, which can take long on a busy machine
     add_test_setup('two_threads', env : ['OMP_NUM_THREADS=2'], timeout_multiplier : 4, is_default : true)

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

     drizzle_exec = executable('drizzle_test',
                           'drizzle_test.c',
                           dependencies : [siril_dep, criterion_dep],
                           link_args : siril_link_arg,
                           c_args : siril_c_flag,
                           cpp_args : siril_cpp_flag)

     test('drizzle_test', drizzle_exec)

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

     test_flis_roundtrip_exec = executable('test_flis_roundtrip',
                                'test_flis_roundtrip.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_roundtrip', test_flis_roundtrip_exec, suite: 'flis')

     test_flis_register_colour_exec = executable('test_flis_register_colour',
                                'test_flis_register_colour.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_register_colour', test_flis_register_colour_exec, suite: 'flis')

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

     test_flis_bytes_exec = executable('test_flis_bytes',
                                'test_flis_bytes.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_bytes', test_flis_bytes_exec, suite: 'flis', args: ['-j2'])

     test_history_sequences_exec = executable('test_history_sequences',
                                'test_history_sequences.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : siril_link_arg,
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_history_sequences', test_history_sequences_exec, suite: 'flis')

     test_history_no_memory_exec = executable('test_history_no_memory',
                                'test_history_no_memory.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : siril_link_arg,
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_history_no_memory', test_history_no_memory_exec, suite: 'flis', args: ['-j2'])

     test_arith_depth_exec = executable('test_arith_depth',
                                'test_arith_depth.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_arith_depth', test_arith_depth_exec, suite: 'flis', args: ['-j2'])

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

     test_undo_steps_exec = executable('test_undo_steps',
                                'test_undo_steps.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_undo_steps', test_undo_steps_exec, suite: 'flis')

     test_flis_selection_exec = executable('test_flis_selection',
                                'test_flis_selection.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_selection', test_flis_selection_exec, suite: 'flis')

     test_flis_damaged_exec = executable('test_flis_damaged',
                                'test_flis_damaged.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_flis_damaged', test_flis_damaged_exec, suite: 'flis')

     test_plain_regressions_exec = executable('test_plain_regressions',
                                'test_plain_regressions.c',
                                dependencies : [siril_dep, criterion_dep],
                                link_args : [siril_link_arg, '-Wl,--unresolved-symbols=ignore-all'],
                                c_args : siril_c_flag,
                                cpp_args : siril_cpp_flag)
     test('test_plain_regressions', test_plain_regressions_exec)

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

     siril_git_exec = executable('siril_git_test',
                                 'siril_git_test.c',
                                 dependencies : [siril_dep, criterion_dep],
                                 link_args : siril_link_arg,
                                 c_args : siril_c_flag,
                                 cpp_args : siril_cpp_flag)

     test('siril_git_test', siril_git_exec)

     # Performance testing
     sorting_perf_exec = executable('sorting_perf',
                                   'measure_sorting.c',
                                   dependencies : siril_dep,
                                   link_args : siril_link_arg,
                                   c_args : siril_c_flag,
                                   cpp_args : siril_cpp_flag)

     test('sorting_perf', sorting_perf_exec, suite: 'perfs', protocol: 'exitcode', is_parallel : false)

endif

