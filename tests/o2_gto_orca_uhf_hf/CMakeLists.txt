if(ENABLE_MPI)
    set(_o2_gto_orca_uhf_hf_launcher "${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 1")
endif()

add_integration_test(
  NAME "O2_gto_orca_UHF_HF"
  LABELS "mrchem;o2_gto_orca_uhf_hf;hf;gto;orca;short"
  COST 100
  LAUNCH_AGENT ${_o2_gto_orca_uhf_hf_launcher}
  INITIAL_GUESS ${CMAKE_CURRENT_LIST_DIR}/initial_guess
  )
