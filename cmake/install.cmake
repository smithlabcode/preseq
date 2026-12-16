# SPDX-License-Identifier: GPL-3.0; Copyright 2026 Andrew D Smith

# One way to install:
# cmake --install build_dir --prefix /path/to/install/root

install(TARGETS preseq RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

# Licenses go in the data dir (e.g., /usr/share/preseq)
install(FILES ${PROJECT_SOURCE_DIR}/data/LICENSE
  DESTINATION ${CMAKE_INSTALL_DATADIR}/preseq
)
