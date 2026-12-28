#******************************************************************************
#
# Copyright (C) 2026 Ittiam Systems Pvt Ltd, Bangalore
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at:
#
# http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#
#******************************************************************************

libavc_add_executable(
  svc_dec_tests
  libsvcdec
  SOURCES ${AVC_ROOT}/tests/decoder/SvcDecTests.cpp
  LIBS GTest::gtest_main
  INCLUDES ${AVC_ROOT}/decoder ${AVC_ROOT}/decoder/svc ${AVC_ROOT}/common
)
gtest_discover_tests(svc_dec_tests ${AVC_GTEST_DISCOVERY_MODE})
