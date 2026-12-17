if(ENABLE_MPI)
    set(_h2_grad_hartree_surface_force_launcher "${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 1")
endif()

add_integration_test(
  NAME "H2_gradient_Hartree_surface_force"
  LABELS "mrchem;H2;hartree;gradient;surface;force;short"
  COST 100
  LAUNCH_AGENT ${_h2_grad_hartree_surface_force_launcher}
  )
