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

#include "YuvSource.h"

#include <algorithm>
#include <cstdint>

namespace libavc {
namespace test {
namespace {

int triangleWave(size_t v, size_t period) {
  size_t half = period / 2;
  size_t pos = v % period;
  return static_cast<int>(pos < half ? pos : (period - pos));
}

}  // namespace

const YuvSource::SyntheticCanvas& YuvSource::sharedCanvas() {
  static const SyntheticCanvas kCanvas = []() {
    SyntheticCanvas canvas;
    constexpr size_t kCanvasW = SyntheticCanvas::kWidth;
    constexpr size_t kCanvasH = SyntheticCanvas::kHeight;

    // Precompute a tileable multi-frequency luma texture canvas using bounded
    // arithmetic (safe under signed/unsigned integer overflow sanitizers).
    canvas.y.resize(kCanvasW * kCanvasH);
    canvas.u.resize((kCanvasW / 2) * (kCanvasH / 2));
    canvas.v.resize((kCanvasW / 2) * (kCanvasH / 2));

    for (size_t y = 0; y < kCanvasH; ++y) {
      for (size_t x = 0; x < kCanvasW; ++x) {
        // Smooth spatially varying contrast envelope [1..8] so DCT
        // coefficients span a wide dynamic range and yield a smooth
        // rate-distortion curve.
        int envX = triangleWave(x, 256);               // [0, 128]
        int envY = triangleWave(y, 256);               // [0, 128]
        int contrast = 1 + ((envX + envY) * 7) / 256;  // [1, 8]

        int base = 96 + triangleWave(x + y, 256) / 4;  // [96, 128]
        int w1 = triangleWave(x * 2 + y, 64) - 16;     // [-16, 16]
        int w2 = triangleWave(x * 3 + y * 5, 24) - 6;  // [-6, 6]
        // Bounded pseudo-random fine texture using XOR/shifts only.
        uint32_t h = static_cast<uint32_t>((x * 73) ^ (y * 151) ^
                                           ((x >> 2) * 37) ^ ((y >> 2) * 97));
        h ^= (h >> 7);
        h ^= ((h & 0xFFFFu) << 9);
        h ^= (h >> 11);
        int grain = static_cast<int>(h & 15u) - 8;  // [-8, 7]

        int detail = ((w1 + w2 * 2 + grain) * contrast) / 4;
        int val = std::clamp(base + detail, 16, 235);
        canvas.y[y * kCanvasW + x] = static_cast<uint8_t>(val);
      }
    }

    for (size_t y = 0; y < kCanvasH / 2; ++y) {
      for (size_t x = 0; x < kCanvasW / 2; ++x) {
        int uVal = 96 + triangleWave(x + y * 2, 128) / 2;
        int vVal = 96 + triangleWave(x * 2 + y, 128) / 2;
        canvas.u[y * (kCanvasW / 2) + x] =
            static_cast<uint8_t>(std::clamp(uVal, 16, 240));
        canvas.v[y * (kCanvasW / 2) + x] =
            static_cast<uint8_t>(std::clamp(vVal, 16, 240));
      }
    }

    return canvas;
  }();
  return kCanvas;
}

std::shared_ptr<YuvSource> YuvSource::fromFile(const std::string& path) {
  auto source = std::make_shared<YuvSource>();
  if (!source->openFile(path)) {
    return nullptr;
  }
  return source;
}

std::shared_ptr<YuvSource> YuvSource::createSynthetic(size_t width,
                                                      size_t height,
                                                      size_t numFrames,
                                                      Format format) {
  auto source = std::make_shared<YuvSource>();
  if (!source->openSynthetic(width, height, numFrames, format)) {
    return nullptr;
  }
  return source;
}

bool YuvSource::openFile(const std::string& path) {
  close();
  auto rawFile = std::make_unique<RawFile>();
  if (!rawFile->open(path, /*readMode=*/true)) {
    return false;
  }
  mMode = Mode::file;
  mRawFile = std::move(rawFile);
  mFilePath = path;
  mFrameIndex = 0;
  return true;
}

bool YuvSource::openSynthetic(size_t width, size_t height, size_t numFrames,
                              Format format) {
  close();
  if (format != Format::yuv420p || width == 0 || height == 0 ||
      (width % 2) != 0 || (height % 2) != 0) {
    return false;
  }
  mMode = Mode::synthetic;
  mWidth = width;
  mHeight = height;
  mNumFrames = numFrames;
  mFrameIndex = 0;
  mFormat = format;
  return true;
}

void YuvSource::close() {
  if (mRawFile) {
    mRawFile->close();
    mRawFile.reset();
  }
  mMode = Mode::none;
  mFilePath.clear();
  mWidth = 0;
  mHeight = 0;
  mNumFrames = 0;
  mFrameIndex = 0;
  mFormat = Format::yuv420p;
}

bool YuvSource::reset() {
  switch (mMode) {
    case Mode::none:
      return false;
    case Mode::file:
      if (!mRawFile || !mRawFile->open(mFilePath, /*readMode=*/true)) {
        return false;
      }
      mFrameIndex = 0;
      return true;
    case Mode::synthetic:
      mFrameIndex = 0;
      return true;
  }
  return false;
}

bool YuvSource::read(RawBuf& buf) {
  switch (mMode) {
    case Mode::none:
      return false;
    case Mode::file:
      if (!mRawFile || !mRawFile->read(buf)) {
        return false;
      }
      ++mFrameIndex;
      return true;
    case Mode::synthetic:
      if (mFrameIndex >= mNumFrames) {
        return false;
      }
      if (!generateFrame(mFrameIndex, buf)) {
        return false;
      }
      ++mFrameIndex;
      return true;
  }
  return false;
}

bool YuvSource::generateFrame(size_t frameIdx, RawBuf& buf) const {
  if (mMode != Mode::synthetic) {
    return false;
  }
  if (buf.format() != Format::yuv420p || buf.bitDepth() != 8 ||
      buf.width() != mWidth || buf.height() != mHeight) {
    return false;
  }

  uint8_t* yPlane = buf.planeData(0);
  uint8_t* uPlane = buf.planeData(1);
  uint8_t* vPlane = buf.planeData(2);
  size_t yStride = buf.stride(0);
  size_t uStride = buf.stride(1);
  size_t vStride = buf.stride(2);
  size_t chromaW = mWidth / 2;
  size_t chromaH = mHeight / 2;
  if (!yPlane || !uPlane || !vPlane || yStride < mWidth || uStride < chromaW ||
      vStride < chromaW) {
    return false;
  }

  const SyntheticCanvas& canvas = sharedCanvas();
  constexpr size_t kCanvasW = SyntheticCanvas::kWidth;
  constexpr size_t kCanvasH = SyntheticCanvas::kHeight;

  // Smooth pan (4 px/frame horizontal, 2 px/frame vertical) well within the
  // +/-16 px motion search range.
  size_t panX = ((frameIdx % kCanvasW) * 4) % kCanvasW;
  size_t panY = ((frameIdx % kCanvasH) * 2) % kCanvasH;

  // Moving textured foreground blocks with varied contrast create realistic
  // per-frame inter-prediction residuals.
  const bool hasBox1 = (mWidth > 80 && mHeight > 120);
  const bool hasBox2 = (mWidth > 64 && mHeight > 96);
  const size_t box1RangeX = hasBox1 ? (mWidth - 80) : 1;
  const size_t box1RangeY = hasBox1 ? (mHeight - 120) : 1;
  const size_t box2RangeX = hasBox2 ? (mWidth - 64) : 1;
  const size_t box2RangeY = hasBox2 ? (mHeight - 96) : 1;

  size_t box1X = hasBox1 ? (((frameIdx % box1RangeX) * 5) % box1RangeX) : 0;
  size_t box1Y =
      hasBox1 ? (36 + (((frameIdx % box1RangeY) * 2) % box1RangeY)) : 0;
  size_t box2X =
      hasBox2 ? (box2RangeX - (((frameIdx % box2RangeX) * 3) % box2RangeX)) : 0;
  size_t box2Y =
      hasBox2 ? (24 + (((frameIdx % box2RangeY) * 3) % box2RangeY)) : 0;

  const size_t modFrameTerm = (frameIdx % 48) * 5;
  const size_t box1FrameTerm = (frameIdx % 32) * 4;
  const size_t box2FrameTerm = (frameIdx % 24) * 3;

  for (size_t y = 0; y < mHeight; ++y) {
    size_t srcY = (y + panY) % kCanvasH;
    const uint8_t* srcRow = &canvas.y[srcY * kCanvasW];
    uint8_t* dstRow = yPlane + y * yStride;
    for (size_t x = 0; x < mWidth; ++x) {
      size_t srcX = (x + panX) % kCanvasW;
      int val = srcRow[srcX];
      // Spatially varied temporal modulation for realistic P-frame residuals
      // without triggering scene-change detection or uniform QP cliffs.
      int localAmp = 1 + static_cast<int>(((x * 3 + y * 5) / 64) % 5);
      int mod =
          ((triangleWave(x + y * 2 + modFrameTerm, 48) - 12) * localAmp) / 4;
      val += mod;

      if (hasBox1 && x >= box1X && x < box1X + 80 && y >= box1Y &&
          y < box1Y + 80) {
        int local =
            40 + triangleWave((x - box1X) * 3 + (y - box1Y) * 2 + box1FrameTerm,
                              32) *
                     5;
        val = (val + local) / 2;
      } else if (hasBox2 && x >= box2X && x < box2X + 64 && y >= box2Y &&
                 y < box2Y + 64) {
        int local =
            45 + triangleWave((x - box2X) * 5 + (y - box2Y) * 3 + box2FrameTerm,
                              24) *
                     7;
        val = (val + local) / 2;
      }

      dstRow[x] = static_cast<uint8_t>(std::clamp(val, 16, 235));
    }
  }

  size_t chromaPanX = panX / 2;
  size_t chromaPanY = panY / 2;
  for (size_t y = 0; y < chromaH; ++y) {
    size_t srcY = (y + chromaPanY) % (kCanvasH / 2);
    const uint8_t* srcURow = &canvas.u[srcY * (kCanvasW / 2)];
    const uint8_t* srcVRow = &canvas.v[srcY * (kCanvasW / 2)];
    uint8_t* dstURow = uPlane + y * uStride;
    uint8_t* dstVRow = vPlane + y * vStride;
    for (size_t x = 0; x < chromaW; ++x) {
      size_t srcX = (x + chromaPanX) % (kCanvasW / 2);
      dstURow[x] = srcURow[srcX];
      dstVRow[x] = srcVRow[srcX];
    }
  }

  return true;
}

bool YuvSource::writeToFile(const std::string& path) const {
  if (mMode != Mode::synthetic) {
    return false;
  }

  RawBuf frameBuf;
  if (!frameBuf.allocBuffer(mWidth, mHeight, /*bitDepth=*/8, mFormat)) {
    return false;
  }

  RawFile outFile;
  if (!outFile.open(path, /*readMode=*/false)) {
    return false;
  }

  for (size_t f = 0; f < mNumFrames; ++f) {
    if (!generateFrame(f, frameBuf) || !outFile.write(frameBuf)) {
      return false;
    }
  }

  outFile.close();
  return true;
}

bool YuvSource::isValid() const {
  switch (mMode) {
    case Mode::none:
      return false;
    case Mode::file:
      return mRawFile && mRawFile->isValid();
    case Mode::synthetic:
      return mWidth > 0 && mHeight > 0;
  }
  return false;
}

bool YuvSource::isEof() const {
  switch (mMode) {
    case Mode::none:
      return true;
    case Mode::file:
      return !mRawFile || mRawFile->isEof();
    case Mode::synthetic:
      return mFrameIndex >= mNumFrames;
  }
  return true;
}

}  // namespace test
}  // namespace libavc
