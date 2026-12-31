find_program(DOXYGEN_PATH doxygen REQUIRED)

if(DOXYGEN_PATH_NOTFOUND)
  message(FATAL_ERROR "Doxygen is needed to build the documentation. Please install it on your system")
  else()
     message(STATUS "Doxygen found.")

     # The style sheets are part of the repository. A download that fails leaves an empty file behind, so that one is
     # done only for a file that is missing or empty, and replaces it only when it has succeeded.
     foreach(stylesheet doxygen-awesome.css doxygen-awesome-sidebar-only.css)
       set(stylesheet_path ${CMAKE_CURRENT_LIST_DIR}/${stylesheet})
       set(stylesheet_size 0)
       if(EXISTS ${stylesheet_path})
         file(SIZE ${stylesheet_path} stylesheet_size)
       endif()
       if(stylesheet_size EQUAL 0)
         set(stylesheet_download ${CMAKE_CURRENT_BINARY_DIR}/${stylesheet})
         file(DOWNLOAD https://raw.githubusercontent.com/jothepro/doxygen-awesome-css/v2.3.1/${stylesheet}
              ${stylesheet_download} STATUS stylesheet_status)
         list(GET stylesheet_status 0 stylesheet_error)
         if(stylesheet_error EQUAL 0)
           file(COPY_FILE ${stylesheet_download} ${stylesheet_path})
         else()
           list(GET stylesheet_status 1 stylesheet_message)
           message(WARNING "Could not download ${stylesheet} for the documentation: ${stylesheet_message}")
         endif()
       endif()
     endforeach()

     add_custom_target(documentation 
       COMMAND ${DOXYGEN_PATH} ${CMAKE_CURRENT_LIST_DIR}/Doxyfile_raspalib WORKING_DIRECTORY ${PROJECT_SOURCE_DIR} 
                      BYPRODUCTS ${CMAKE_BINARY_DIR}/html/raspalib
       COMMAND ${DOXYGEN_PATH} ${CMAKE_CURRENT_LIST_DIR}/Doxyfile_raspa WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
                     BYPRODUCTS ${CMAKE_BINARY_DIR}/html/index.html
     )
     add_custom_command(
     TARGET documentation POST_BUILD COMMAND echo "Documentation successfully generated. You can preview at: ${CMAKE_BINARY_DIR}/html/index.html")
endif()
