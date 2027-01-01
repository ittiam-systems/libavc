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

#include <gtest/gtest.h>

#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <tuple>
#include <vector>

#include "EncHelper.h"
#include "EncTestUtils.h"
#include "TestEnums.h"
#include "TestUtils.h"

namespace libavc {
namespace test {

struct EncodeStreamConfig {
  std::string filename;
  size_t width;
  size_t height;
  Format format;
};

void PrintTo(const EncodeStreamConfig& config, ::std::ostream* os) {
  *os << config.filename;
}

class EncTestFixture
    : public ::testing::TestWithParam<std::tuple<EncodeStreamConfig, size_t>> {
 protected:
  EncTestFixture() = default;
  ~EncTestFixture() override = default;
};

TEST_P(EncTestFixture, EncodeVerify) {
  auto [config, cores] = GetParam();

  std::string inputPath = getFullPath(config.filename);
  std::string suffix = "_c" + std::to_string(cores);
  ScopedTempFile outBitstream("temp_output" + suffix, ".h264");
  ScopedTempFile reconMd5("temp_recon_md5" + suffix, ".txt");

  std::ifstream f(inputPath);
  if (!f.good()) {
    GTEST_FAIL() << "Input file not found: " << inputPath;
  }
  f.close();

  auto encBuilder = EncHelper::Builder()
                        .setInputFilePath(inputPath)
                        .setOutFilePath(outBitstream.path())
                        .setOutputReconMd5Path(reconMd5.path())
                        .setFormat(config.format)
                        .setResolution(config.width, config.height)
                        .setFrameRate(30000, 1000)
                        .setCores(cores);

  std::unique_ptr<EncHelper> helper = encBuilder.build();
  ASSERT_NE(helper, nullptr)
      << "Failed to build EncHelper for input: " << inputPath;
  EXPECT_TRUE(helper->encodeFile())
      << "Encoding failed for input: " << inputPath;

  verifyBitstreamDecodesMatchingRecon(outBitstream.path(), reconMd5.path(),
                                      cores);
}

static const std::vector<EncodeStreamConfig> kEncodeStreams = {
    {"bbb_176x144_yuv420.yuv", 176, 144, Format::yuv420p}};

INSTANTIATE_TEST_SUITE_P(EncoderRegression, EncTestFixture,
                         ::testing::Combine(::testing::ValuesIn(kEncodeStreams),
                                            ::testing::Values(1, 2, 3, 4)));

}  // namespace test
}  // namespace libavc
