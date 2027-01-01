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

#pragma once

#include <ostream>
#include <string>

#include "TestEnums.h"

namespace libavc {
namespace test {

// Resolves a test asset path relative to AVC_TEST_DIR when set.
std::string getFullPath(const std::string& filename);

// Returns a process-unique path inside GTest's temporary directory.
std::string makeTempPath(const std::string& baseName, const std::string& ext);

// RAII guard for a process-unique temporary file that cleans up any stale file
// on construction and removes the file automatically on destruction.
class ScopedTempFile {
 public:
  ScopedTempFile(const std::string& baseName, const std::string& ext);
  ~ScopedTempFile();

  ScopedTempFile(const ScopedTempFile&) = delete;
  ScopedTempFile& operator=(const ScopedTempFile&) = delete;

  ScopedTempFile(ScopedTempFile&& other) noexcept;
  ScopedTempFile& operator=(ScopedTempFile&& other) noexcept;

  const std::string& path() const { return mPath; }
  const char* c_str() const { return mPath.c_str(); }

 private:
  std::string mPath;
};

// GTest printer for FrameType.
void PrintTo(FrameType type, ::std::ostream* os);

}  // namespace test
}  // namespace libavc
