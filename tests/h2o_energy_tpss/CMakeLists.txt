if(ENABLE_MPI)
    set(_h2o_energy_tpss_launcher "${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 1")
endif()

if(ENABLE_LIBXC)
add_integration_test(
  NAME "H2O_energy_TPSS"
  LABELS "mrchem;H2O;dft;mgga;tpss;energy;libxc;short"
  COST 100
  LAUNCH_AGENT ${_h2o_energy_tpss_launcher}
  INITIAL_GUESS ${CMAKE_CURRENT_LIST_DIR}/initial_guess
  )
endif()
