# Copyright 2024 ByteDance and/or its affiliates.
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#      http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

import unittest
from unittest.mock import patch

import torch
import torch.nn.functional as F

with patch.dict("os.environ", LAYERNORM_TYPE="torch"):
    from protenix.model.triangular.layers import Attention


class TestTriangleAttention(unittest.TestCase):
    @torch.no_grad()
    def test_short_query_scaling(self) -> None:
        attention = Attention(4, 4, 4, c_hidden=4, no_heads=1, gating=False).eval()
        for layer in (
            attention.linear_q,
            attention.linear_k,
            attention.linear_v,
            attention.linear_o,
        ):
            layer.weight.copy_(torch.eye(4))

        # Only the query length determines whether attention falls back to Torch.
        x = torch.eye(4).repeat(5, 1).unsqueeze(0)
        q, kv = x[:, :16], x[:, :17]
        expected = F.scaled_dot_product_attention(q, kv, kv)
        for backend in ("torch", "triattention", "cuequivariance", "deepspeed"):
            with self.subTest(backend=backend):
                actual = attention(q, kv, triangle_attention=backend)
                torch.testing.assert_close(actual, expected)
