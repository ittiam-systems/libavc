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
#include <mutex>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "BitsBuf.h"
#include "BitsFile.h"
#include "RawBuf.h"
#include "TestEnums.h"
#include "YuvSource.h"

class EncHelper {
 public:
  struct FrameInfo {
    bool outputPresent = false;
    size_t outputBytes = 0;
    libavc::test::FrameType frameType = libavc::test::FrameType::na;
    uint32_t timestampLow = 0;
    uint32_t timestampHigh = 0;
  };

  class Builder {
   public:
    Builder() = default;
    ~Builder() = default;

    Builder& setFormat(libavc::test::Format format) {
      mFormat = format;
      return *this;
    }
    Builder& setCores(size_t cores) {
      mCores = cores;
      return *this;
    }
    Builder& setArch(libavc::test::Arch arch) {
      mArch = arch;
      return *this;
    }
    Builder& setResolution(size_t width, size_t height) {
      mWidth = width;
      mHeight = height;
      return *this;
    }
    Builder& setBitrate(size_t bitrate) {
      mBitrate = bitrate;
      return *this;
    }
    Builder& setFrameRate(size_t num, size_t denom) {
      mFrameRateNum = num;
      mFrameRateDenom = denom;
      return *this;
    }
    Builder& setRcMode(size_t rcMode) {
      mRcMode = rcMode;
      return *this;
    }  // Rate control mode: NONE (0), STORAGE (1), CBR_NON_LOW_DELAY (2), CBR_LOW_DELAY (3)
    Builder& setRcMode(libavc::test::RcMode rcMode) {
      mRcMode = static_cast<size_t>(rcMode);
      return *this;
    }
    Builder& setVbvParams(size_t vbvBufferDelay, size_t vbvBufSize = 0) {
      mVbvBufferDelay = vbvBufferDelay;
      mVbvBufSize = vbvBufSize;
      return *this;
    }
    Builder& setFrameQp(size_t qp) {
      mFrameQp = qp;
      return *this;
    }
    Builder& setQpRange(size_t minQp, size_t maxQp) {
      mMinQp = minQp;
      mMaxQp = maxQp;
      return *this;
    }

    // Coding Tool & GOP Parameters
    Builder& setQualityPreset(size_t preset) {
      mQualityPreset = preset;
      return *this;
    }  // Quality or speed preset
    Builder& setGopParameters(size_t iInterval, size_t idrInterval,
                              size_t bframes = 0) {
      mIInterval = iInterval;
      mIdrInterval = idrInterval;
      mBframes = bframes;
      return *this;
    }
    Builder& setProfileAndLevel(size_t profile, size_t level) {
      mProfile = profile;
      mLevel = level;
      return *this;
    }

    // File & Source I/O Parameters
    Builder& setInputFilePath(const std::string& path) {
      mInputFilePath = path;
      mYuvSource.reset();
      return *this;
    }
    Builder& setYuvSource(std::shared_ptr<libavc::test::YuvSource> source) {
      mYuvSource = std::move(source);
      mInputFilePath.reset();
      return *this;
    }
    Builder& setOutFilePath(const std::string& path) {
      mOutFilePath = path;
      return *this;
    }
    Builder& setOutputReconMd5Path(const std::string& path) {
      mReconMd5FilePath = path;
      return *this;
    }

    // Validates parameters and returns an initialized EncHelper instance
    std::unique_ptr<EncHelper> build();

   private:
    libavc::test::Format mFormat = libavc::test::Format::yuv420p;
    size_t mCores = 1;
    libavc::test::Arch mArch = libavc::test::Arch::defaultArch;
    size_t mWidth = 0;
    size_t mHeight = 0;
    size_t mBitrate = 1000000;
    size_t mFrameRateNum = 30;
    size_t mFrameRateDenom = 1;
    size_t mRcMode = 1;
    size_t mVbvBufferDelay = 1000;
    size_t mVbvBufSize = 0;
    size_t mFrameQp = 26;
    size_t mMinQp = 4;
    size_t mMaxQp = 51;
    size_t mQualityPreset = 2;
    size_t mIInterval = 30;
    size_t mIdrInterval = 30;
    size_t mBframes = 0;
    size_t mProfile = 0;
    size_t mLevel = 41;

    std::optional<std::string> mInputFilePath;
    std::shared_ptr<libavc::test::YuvSource> mYuvSource;
    std::optional<std::string> mOutFilePath;
    std::optional<std::string> mReconMd5FilePath;
    friend class EncHelper;
  };

  ~EncHelper() { deinitEncoder(); }

  // Executes the entire encoding process using the configured input/output
  // files. Computes plane-by-plane MD5 checksums of reconstruction frames
  // and writes them to the specified output file.
  bool encodeFile();

  // Low-level frame encoding
  bool encodeHeader();
  bool readInputFrame();
  bool encodeFrame(bool& bytesProduced, bool noInput = false);
  bool encodeFrame(FrameInfo& frameInfo, bool noInput = false);
  bool flushEncoder();
  bool finishEncoding();
  void deinitEncoder();

  // Dynamic rate control updates (applied on the next encode call)
  bool setVbvParams(size_t vbvBufferDelay, size_t vbvBufSize = 0);
  bool setFrameRate(size_t srcFrameRate, size_t tgtFrameRate);
  bool setQp(size_t initQp, size_t minQp = 4, size_t maxQp = 51);

  // Encoded frame statistics collected across encodeFrame() calls
  const std::vector<FrameInfo>& encodedFrames() const { return mEncodedFrames; }
  bool isLast() const { return mIsLast; }

  // Thread-safe helpers for reconstruction frames
  void addReconMd5(const std::string& md5);
  std::string computeReconFrameMd5(void* pv_recon_buf);

 private:
  EncHelper() = default;  // Private constructor, instantiated only via Builder
  bool initEncoder();

  void* mCodec = nullptr;       // Opaque pointer to internal iv_obj_t
  void* mMemRecords = nullptr;  // Opaque pointer to iv_mem_rec_t array
  size_t mNumMemRecords = 0;
  bool mIsLast = false;
  uint32_t mTimestampLow = 0;

  libavc::test::Format mFormat = libavc::test::Format::yuv420p;
  size_t mCores = 1;
  libavc::test::Arch mArch = libavc::test::Arch::defaultArch;
  size_t mWidth = 0;
  size_t mHeight = 0;
  size_t mBitrate = 1000000;
  size_t mFrameRateNum = 30;
  size_t mFrameRateDenom = 1;
  size_t mRcMode = 1;
  size_t mVbvBufferDelay = 1000;
  size_t mVbvBufSize = 0;
  size_t mFrameQp = 26;
  size_t mMinQp = 4;
  size_t mMaxQp = 51;
  size_t mQualityPreset = 2;
  size_t mIInterval = 30;
  size_t mIdrInterval = 30;
  size_t mBframes = 0;
  size_t mProfile = 0;
  size_t mLevel = 41;

  std::optional<std::string> mInputFilePath;
  std::optional<std::string> mOutFilePath;
  std::optional<std::string> mReconMd5FilePath;

  std::mutex mReconMutex;
  std::vector<std::string> mReconMd5s;
  std::vector<FrameInfo> mEncodedFrames;

  std::shared_ptr<libavc::test::YuvSource> mYuvSource;
  BitsFile mBitsFile;

  RawBuf mInputBuf;
  RawBuf mReconBuf;
  BitsBuf mOutputBuf;
};
