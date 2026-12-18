target_sources(mrchem-tests
  PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/gto_serenity.cpp
  )

target_link_libraries(mrchem-tests PRIVATE ${MRCHEM_HDF5_LIBRARIES}) # gto_serenity.cpp reads HDF5 itself

add_Catch_test(
  NAME gto_serenity
  LABELS "gto_serenity;gto;serenity;hdf5;short"
  REFERENCE_FILES ${CMAKE_CURRENT_SOURCE_DIR}/serenity_h2o
  )
