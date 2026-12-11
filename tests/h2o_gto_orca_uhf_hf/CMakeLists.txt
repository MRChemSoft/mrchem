if(ENABLE_MPI)
    set(_h2o_gto_orca_uhf_hf_launcher "${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 1")
endif()

add_integration_test(
  NAME "H2O_gto_orca_UHF_HF"
  LABELS "mrchem;h2o_gto_orca_uhf_hf;hf;gto;orca;short"
  COST 100
  LAUNCH_AGENT ${_h2o_gto_orca_uhf_hf_launcher}
  INITIAL_GUESS ${CMAKE_CURRENT_LIST_DIR}/initial_guess
  )
