/******************************************************************************
 *
 * Copyright (C) 2026 Ittiam Systems Pvt Ltd, Bangalore
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at:
 *
 * http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 *
 ******************************************************************************/

#include "TestUtils.h"

#include <gtest/gtest.h>

#if defined(_WIN32)
#include <process.h>
#else
#include <unistd.h>
#endif

#include <cstdio>
#include <cstdlib>
#include <utility>

namespace libavc {
namespace test {

std::string getFullPath(const std::string& filename) {
  if (const char* envPath = std::getenv("AVC_TEST_DIR")) {
    return std::string(envPath) + "/" + filename;
  }
  return filename;
}

std::string makeTempPath(const std::string& baseName, const std::string& ext) {
#if defined(_WIN32)
  const auto pid = static_cast<unsigned long>(_getpid());
#else
  const auto pid = static_cast<unsigned long>(getpid());
#endif
  return ::testing::TempDir() + baseName + "_" + std::to_string(pid) + ext;
}

ScopedTempFile::ScopedTempFile(const std::string& baseName,
                               const std::string& ext)
    : mPath(makeTempPath(baseName, ext)) {
  std::remove(mPath.c_str());
}

ScopedTempFile::~ScopedTempFile() {
  if (!mPath.empty()) {
    std::remove(mPath.c_str());
  }
}

ScopedTempFile::ScopedTempFile(ScopedTempFile&& other) noexcept
    : mPath(std::move(other.mPath)) {
  other.mPath.clear();
}

ScopedTempFile& ScopedTempFile::operator=(ScopedTempFile&& other) noexcept {
  if (this != &other) {
    if (!mPath.empty()) {
      std::remove(mPath.c_str());
    }
    mPath = std::move(other.mPath);
    other.mPath.clear();
  }
  return *this;
}

void PrintTo(FrameType type, ::std::ostream* os) {
  switch (type) {
    case FrameType::na:
      *os << "NA_FRAME";
      break;
    case FrameType::i:
      *os << "I_FRAME";
      break;
    case FrameType::p:
      *os << "P_FRAME";
      break;
    case FrameType::b:
      *os << "B_FRAME";
      break;
    case FrameType::idr:
      *os << "IDR_FRAME";
      break;
    case FrameType::notCoded:
      *os << "NOT_CODED_FRAME";
      break;
  }
}

}  // namespace test
}  // namespace libavc
