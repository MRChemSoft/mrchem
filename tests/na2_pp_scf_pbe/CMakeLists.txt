if(ENABLE_MPI)
    set(_na2_pp_scf_pbe_launcher "${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 1")
endif()

configure_file(${CMAKE_CURRENT_SOURCE_DIR}/psppar.Na ${CMAKE_CURRENT_BINARY_DIR}/psppar.Na COPYONLY)

if(ENABLE_XCFUN)
add_integration_test(
  NAME "Na2_PP_SCF_PBE"
  LABELS "mrchem;Na2;scf;dft;pbe;pp;psp;nlcc;xcfun;short"
  COST 100
  LAUNCH_AGENT ${_na2_pp_scf_pbe_launcher}
  )
endif()
