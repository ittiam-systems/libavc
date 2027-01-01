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

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "RawBuf.h"
#include "RawFile.h"
#include "TestEnums.h"

namespace libavc {
namespace test {

// Provides YUV frames sequentially into a RawBuf either from a raw YUV file
// on disk or from a deterministic, sanitizer-safe synthetic YUV420p generator.
class YuvSource {
 public:
  YuvSource() = default;
  ~YuvSource() = default;

  YuvSource(const YuvSource&) = delete;
  YuvSource& operator=(const YuvSource&) = delete;
  YuvSource(YuvSource&&) noexcept = default;
  YuvSource& operator=(YuvSource&&) noexcept = default;

  // Creates a file-backed YUV source reading frames from disk.
  // Returns nullptr if the file cannot be opened.
  static std::shared_ptr<YuvSource> fromFile(const std::string& path);

  // Creates a deterministic, sanitizer-safe synthetic YUV420p source with
  // smoothly panning multi-frequency texture and moving foreground blocks.
  // Returns nullptr if the dimensions or format are invalid.
  static std::shared_ptr<YuvSource> createSynthetic(
      size_t width, size_t height, size_t numFrames,
      Format format = Format::yuv420p);

  // Opens a raw YUV file for reading.
  bool openFile(const std::string& path);

  // Configures this source as a deterministic synthetic YUV420p generator.
  bool openSynthetic(size_t width, size_t height, size_t numFrames,
                     Format format = Format::yuv420p);

  void close();

  // Resets the source back to frame 0.
  bool reset();

  // Reads or generates the next frame into buf. Returns false on EOF or error.
  bool read(RawBuf& buf);

  // Generates the synthetic frame at frameIdx into buf without advancing the
  // sequential cursor. Only valid for synthetic sources.
  bool generateFrame(size_t frameIdx, RawBuf& buf) const;

  // Materializes all frames of a synthetic source to a raw YUV file on disk.
  bool writeToFile(const std::string& path) const;

  bool isValid() const;
  bool isEof() const;
  bool isSynthetic() const { return mMode == Mode::synthetic; }

  size_t width() const { return mWidth; }
  size_t height() const { return mHeight; }
  size_t numFrames() const { return mNumFrames; }
  size_t frameIndex() const { return mFrameIndex; }
  Format format() const { return mFormat; }

 private:
  enum class Mode {
    none,
    file,
    synthetic,
  };

  struct SyntheticCanvas {
    static constexpr size_t kWidth = 1024;
    static constexpr size_t kHeight = 512;
    std::vector<uint8_t> y;
    std::vector<uint8_t> u;
    std::vector<uint8_t> v;
  };

  static const SyntheticCanvas& sharedCanvas();

  Mode mMode = Mode::none;
  std::unique_ptr<RawFile> mRawFile;
  std::string mFilePath;
  size_t mWidth = 0;
  size_t mHeight = 0;
  size_t mNumFrames = 0;
  size_t mFrameIndex = 0;
  Format mFormat = Format::yuv420p;
};

}  // namespace test
}  // namespace libavc
