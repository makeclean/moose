###############################################################################
################### MOOSE Application Standard Makefile #######################
###############################################################################
THIS_MODULE_DIR    ?= $(shell dirname `pwd`)
MODULE_DIR         ?= $(shell dirname $(THIS_MODULE_DIR))
MOOSE_DIR          ?= $(shell dirname $(MODULE_DIR))
FRAMEWORK_DIR      ?= $(MOOSE_DIR)/framework
ADDITIONAL_CPPFLAGS += -Wall -Wextra -DMOOSE_UNIT_TEST
###############################################################################

# Extra stuff for GTEST
ADDITIONAL_INCLUDES := -isystem $(FRAMEWORK_DIR)/contrib/gtest
ADDITIONAL_INCLUDES += -isystem $(MOOSE_DIR)/unit/include
ADDITIONAL_LIBS     := $(FRAMEWORK_DIR)/contrib/gtest/libgtest.la

# framework
include $(FRAMEWORK_DIR)/build.mk
include $(FRAMEWORK_DIR)/moose.mk

################################## MODULES ####################################
MFEM_NAVIER_STOKES := yes
include $(MOOSE_DIR)/modules/modules.mk
###############################################################################

APPLICATION_DIR  := $(shell pwd)
APPLICATION_NAME := mfem_navier_stokes-unit
BUILD_EXEC       := yes
app_BASE_DIR     :=
DEP_APPS         ?= $(shell $(FRAMEWORK_DIR)/scripts/find_dep_apps.py $(APPLICATION_NAME))
include $(FRAMEWORK_DIR)/app.mk

mfem_navier_stokes_unit_srcfiles := $(shell find $(APPLICATION_DIR)/src -name "*.C")
mfem_navier_stokes_unit_deps := $(patsubst %.C, %.$(obj-suffix).d, $(mfem_navier_stokes_unit_srcfiles))
-include $(mfem_navier_stokes_unit_deps)
