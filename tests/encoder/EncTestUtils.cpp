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

#include "EncTestUtils.h"

#include <algorithm>
#include <memory>

#include "DecHelper.h"
#include "TestEnums.h"

namespace libavc {
namespace test {

LeakyBucketTrace simulateLeakyBucket(
    const std::vector<EncHelper::FrameInfo>& frames, double bitrateBps,
    double fps) {
  LeakyBucketTrace trace;
  trace.peakFullnessBits.reserve(frames.size());
  trace.postDrainFullnessBits.reserve(frames.size());

  const double drainBitsPerFrame = bitrateBps / fps;
  double fullness = 0.0;
  for (const auto& frame : frames) {
    fullness += static_cast<double>(frame.outputBytes) * 8.0;
    trace.peakFullnessBits.push_back(fullness);
    fullness = std::max(0.0, fullness - drainBitsPerFrame);
    trace.postDrainFullnessBits.push_back(fullness);
  }
  return trace;
}

void encodeFrameRange(EncHelper& helper, size_t startIdx, size_t endIdx) {
  for (size_t i = startIdx; i < endIdx; ++i) {
    ASSERT_TRUE(helper.readInputFrame()) << "Failed to read frame " << i;
    EncHelper::FrameInfo info;
    ASSERT_TRUE(helper.encodeFrame(info)) << "Failed to encode frame " << i;
  }
}

void verifyBitstreamDecodesMatchingRecon(const std::string& bitstreamPath,
                                         const std::string& reconMd5Path,
                                         size_t cores) {
  auto decBuilder = DecHelper::Builder()
                        .setInputFilePath(bitstreamPath)
                        .setRefMd5Path(reconMd5Path)
                        .setFormat(Format::yuv420p)
                        .setCores(cores);
  std::unique_ptr<DecHelper> decHelper = decBuilder.build();
  ASSERT_NE(decHelper, nullptr)
      << "Failed to build DecHelper for input: " << bitstreamPath;
  EXPECT_TRUE(decHelper->decodeFile())
      << "Decoding failed for input: " << bitstreamPath;
}

std::string coreCountParamName(const ::testing::TestParamInfo<size_t>& info) {
  return std::to_string(info.param) + (info.param == 1 ? "Core" : "Cores");
}

}  // namespace test
}  // namespace libavc
