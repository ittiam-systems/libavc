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

#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <vector>

extern "C"
{
#include "ih264_typedefs.h"
#include "isvcd.h"
#include "iv.h"
#include "ivd.h"
}

namespace
{

void *alignedAlloc(void * /*ctxt*/, WORD32 alignment, WORD32 size)
{
  void *buf = nullptr;
  if(0 != posix_memalign(&buf, alignment, size))
  {
    return nullptr;
  }
  return buf;
}

void alignedFree(void * /*ctxt*/, void *buf) { free(buf); }

class BitWriter
{
 public:
  void put(uint32_t value, int bits)
  {
    for(int i = bits - 1; i >= 0; i--)
    {
      bits_.push_back((value >> i) & 1u);
    }
  }

  void ue(uint32_t value)
  {
    uint32_t code = value + 1;
    int width = 0;
    for(uint32_t tmp = code; tmp; tmp >>= 1)
    {
      width++;
    }
    put(0, width - 1);
    put(code, width);
  }

  std::vector<uint8_t> finish(size_t targetLen) const
  {
    std::vector<uint8_t> bits = bits_;
    if(bits.size() > targetLen * 8)
    {
      bits.resize(targetLen * 8);
    }
    while(bits.size() < targetLen * 8)
    {
      bits.push_back(1);
    }
    std::vector<uint8_t> out(targetLen, 0);
    for(size_t i = 0; i < bits.size(); i++)
    {
      out[i / 8] = static_cast<uint8_t>((out[i / 8] << 1) | bits[i]);
    }
    return out;
  }

 private:
  std::vector<uint8_t> bits_;
};

void writeHrd(BitWriter &writer)
{
  writer.ue(30);
  writer.put(0, 8);
  for(int i = 0; i < 31; i++)
  {
    writer.ue(255);
    writer.ue(255);
    writer.put(1, 1);
  }
  writer.put(0x15, 5);
  writer.put(0x15, 5);
  writer.put(0x15, 5);
  writer.put(0x15, 5);
}

// Builds a subset SPS whose VUI extension declares 1024 entries and keeps
// reading HRD fields past the end of the NAL.
std::vector<uint8_t> makeTruncatedSubsetSps(size_t payloadLen)
{
  BitWriter writer;
  writer.put(0x6f, 8);
  writer.put(83, 8);
  writer.put(0, 8);
  writer.put(31, 8);
  writer.ue(0);
  writer.ue(1);
  writer.ue(0);
  writer.ue(0);
  writer.put(0, 1);
  writer.put(0, 1);
  writer.ue(0);
  writer.ue(0);
  writer.ue(0);
  writer.ue(0);
  writer.put(0, 1);
  writer.ue(1);
  writer.ue(1);
  writer.put(1, 1);
  writer.put(1, 1);
  writer.put(0, 1);
  writer.put(0, 1);
  writer.put(0, 1);
  writer.put(0, 2);
  writer.put(0, 1);
  writer.put(0, 2);
  writer.put(0, 1);
  writer.put(0, 1);
  writer.put(1, 1);
  writer.ue(1023);
  for(int i = 0; i < 1024; i++)
  {
    writer.put(1, 3);
    writer.put(1, 4);
    writer.put(1, 3);
    writer.put(1, 1);
    writer.put(0xA5A5A5A5u, 32);
    writer.put(0x5A5A5A5Au, 32);
    writer.put(1, 1);
    writer.put(1, 1);
    writeHrd(writer);
    writer.put(1, 1);
    writeHrd(writer);
    writer.put(1, 1);
    writer.put(1, 1);
  }
  return writer.finish(payloadLen);
}

// Places the truncated subset SPS at the end of the SVC non-VCL NAL arena.
std::vector<uint8_t> buildTruncatedVuiStream()
{
  const size_t fillerPayloadLen = 1992238;
  const size_t subsetPayloadLen = 104862;
  std::vector<uint8_t> subset = makeTruncatedSubsetSps(subsetPayloadLen);

  std::vector<uint8_t> stream;
  const uint8_t fillerStart[] = {0x00, 0x00, 0x00, 0x01, 0x0c};
  stream.insert(stream.end(), fillerStart, fillerStart + sizeof(fillerStart));
  stream.insert(stream.end(), fillerPayloadLen, 0xff);
  const uint8_t subsetStart[] = {0x00, 0x00, 0x01};
  stream.insert(stream.end(), subsetStart, subsetStart + sizeof(subsetStart));
  stream.insert(stream.end(), subset.begin(), subset.end());
  const uint8_t tail[] = {0x00, 0x00, 0x00, 0x01, 0x65, 0x80, 0x00, 0x00, 0x00, 0x01};
  stream.insert(stream.end(), tail, tail + sizeof(tail));
  return stream;
}

iv_obj_t *createSvcDecoder()
{
  isvcd_create_ip_t createIp{};
  isvcd_create_op_t createOp{};

  createIp.s_ivd_create_ip_t.e_cmd = IVD_CMD_CREATE;
  createIp.s_ivd_create_ip_t.u4_share_disp_buf = 0;
  createIp.s_ivd_create_ip_t.e_output_format = IV_YUV_420P;
  createIp.s_ivd_create_ip_t.pf_aligned_alloc = alignedAlloc;
  createIp.s_ivd_create_ip_t.pf_aligned_free = alignedFree;
  createIp.s_ivd_create_ip_t.pv_mem_ctxt = nullptr;
  createIp.s_ivd_create_ip_t.u4_size = sizeof(isvcd_create_ip_t);
  createOp.s_ivd_create_op_t.u4_size = sizeof(isvcd_create_op_t);

  if(IV_SUCCESS != isvcd_api_function(nullptr, &createIp, &createOp))
  {
    return nullptr;
  }

  iv_obj_t *codec = (iv_obj_t *) createOp.s_ivd_create_op_t.pv_handle;
  codec->pv_fxns = (void *) &isvcd_api_function;
  codec->u4_size = sizeof(iv_obj_t);
  return codec;
}

void setHeaderDecodeMode(iv_obj_t *codec)
{
  ivd_ctl_set_config_ip_t setIp{};
  ivd_ctl_set_config_op_t setOp{};
  setIp.e_frm_skip_mode = IVD_SKIP_NONE;
  setIp.e_frm_out_mode = IVD_DISPLAY_FRAME_OUT;
  setIp.e_vid_dec_mode = IVD_DECODE_HEADER;
  setIp.e_cmd = IVD_CMD_VIDEO_CTL;
  setIp.e_sub_cmd = IVD_CMD_CTL_SETPARAMS;
  setIp.u4_size = sizeof(setIp);
  setOp.u4_size = sizeof(setOp);
  isvcd_api_function(codec, &setIp, &setOp);
}

void destroySvcDecoder(iv_obj_t *codec)
{
  ivd_delete_ip_t deleteIp{};
  ivd_delete_op_t deleteOp{};
  deleteIp.e_cmd = IVD_CMD_DELETE;
  deleteIp.u4_size = sizeof(ivd_delete_ip_t);
  deleteOp.u4_size = sizeof(ivd_delete_op_t);
  isvcd_api_function(codec, &deleteIp, &deleteOp);
}

void decodeBuffer(iv_obj_t *codec, const uint8_t *data, size_t size)
{
  size_t calls = 0;
  while(size > 0 && calls < 100)
  {
    isvcd_video_decode_ip_t decIp{};
    isvcd_video_decode_op_t decOp{};
    decIp.s_ivd_video_decode_ip_t.e_cmd = IVD_CMD_VIDEO_DECODE;
    decIp.s_ivd_video_decode_ip_t.pv_stream_buffer = (void *) data;
    decIp.s_ivd_video_decode_ip_t.u4_num_Bytes = (UWORD32) size;
    decIp.s_ivd_video_decode_ip_t.u4_size = sizeof(isvcd_video_decode_ip_t);
    decOp.s_ivd_video_decode_op_t.u4_size = sizeof(isvcd_video_decode_op_t);

    isvcd_api_function(codec, &decIp, &decOp);

    size_t consumed = decOp.s_ivd_video_decode_op_t.u4_num_bytes_consumed;
    if(consumed == 0)
    {
      consumed = 4;
    }
    if(consumed > size)
    {
      consumed = size;
    }
    data += consumed;
    size -= consumed;
    calls++;
  }
}

}  // namespace

TEST(SvcDecRegression, TruncatedSubsetSpsVuiExtDoesNotOverread)
{
  std::vector<uint8_t> stream = buildTruncatedVuiStream();
  iv_obj_t *codec = createSvcDecoder();
  ASSERT_NE(codec, nullptr);

  setHeaderDecodeMode(codec);
  decodeBuffer(codec, stream.data(), stream.size());
  destroySvcDecoder(codec);
}
