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

import math
from typing import Any, Optional

import torch
import triton

from protenix.model.tri_attention.backward import (
    _attention_bwd_dbias2,
    _attention_bwd_dkdv,
    _attention_bwd_dq,
    _attention_bwd_preprocess,
)
from protenix.model.tri_attention.forward import _attention_fwd


def get_tag(x: int) -> int:
    if x > 4096:
        return 4096
    return math.ceil(x / 32) * 32


class TriAttentionFunction(torch.autograd.Function):
    @staticmethod
    def forward(
        ctx: Any,
        Q: torch.Tensor,
        K: torch.Tensor,
        V: torch.Tensor,
        Bias1: torch.Tensor,
        Bias2: torch.Tensor,
        deterministic: bool = False,
    ) -> torch.Tensor:
        Q = Q.contiguous()
        K = K.contiguous()
        V = V.contiguous()
        Bias1 = Bias1.contiguous()
        Bias2 = Bias2.contiguous()

        B, N, S, H, D = Q.shape
        TAG_N = get_tag(S)
        O = torch.empty_like(Q)
        M = torch.empty((B, N, S, H), device=Q.device, dtype=torch.float32)
        L = torch.empty((B, N, S, H), device=Q.device, dtype=torch.float32)

        grid = lambda args: (triton.cdiv(S, args["BLOCK_M"]), H, B * N)
        _attention_fwd[grid](
            Q,
            K,
            V,
            O,
            Bias1,
            Bias2,
            M,
            L,
            N,
            S,
            H,
            HEAD_DIM=D,
            TAG_N=TAG_N,
            deterministic=deterministic,
        )

        ctx.save_for_backward(Q, K, V, Bias1, Bias2, O, M, L)
        ctx.deterministic = deterministic
        return O

    @staticmethod
    def backward(
        ctx: Any, DO: torch.Tensor
    ) -> tuple[
        Optional[torch.Tensor],
        Optional[torch.Tensor],
        Optional[torch.Tensor],
        Optional[torch.Tensor],
        Optional[torch.Tensor],
        None,
    ]:
        Q, K, V, Bias1, Bias2, O, M, L = ctx.saved_tensors
        deterministic = ctx.deterministic
        DO = DO.to(Q.dtype).contiguous()
        needs_dq, needs_dk, needs_dv, needs_dbias1, needs_dbias2 = (
            ctx.needs_input_grad[:5]
        )
        if not (needs_dq or needs_dk or needs_dv or needs_dbias1 or needs_dbias2):
            return None, None, None, None, None, None

        B, N, S, H, D = Q.shape
        TAG_N = get_tag(S)
        Delta = torch.empty_like(M)
        grid = lambda args: (triton.cdiv(S, args["BLOCK_M"]), H, B * N)
        _attention_bwd_preprocess[grid](O, DO, Delta, N, S, H, HEAD_DIM=D, TAG_N=TAG_N)

        DK: Optional[torch.Tensor] = None
        DV: Optional[torch.Tensor] = None
        DBias1: Optional[torch.Tensor] = None
        if needs_dk or needs_dv or needs_dbias1:
            DK = torch.empty_like(K)
            DV = torch.empty_like(V)
            DBias1_head = (
                torch.empty((B, N, H, S), device=Bias1.device, dtype=torch.float32)
                if needs_dbias1
                else Bias1
            )
            grid = lambda args: (triton.cdiv(S, args["BLOCK_M"]), H, B * N)
            _attention_bwd_dkdv[grid](
                Q,
                K,
                V,
                Bias1,
                Bias2,
                M,
                L,
                Delta,
                DK,
                DV,
                DO,
                DBias1_head,
                N,
                S,
                H,
                HEAD_DIM=D,
                TAG_N=TAG_N,
                deterministic=deterministic,
                COMPUTE_DBIAS1=needs_dbias1,
            )
            if needs_dbias1:
                DBias1 = DBias1_head.sum(dim=2).view(B, N, 1, 1, S).to(Bias1.dtype)
            if not needs_dk:
                DK = None
            if not needs_dv:
                DV = None

        DQ: Optional[torch.Tensor] = None
        if needs_dq:
            DQ = torch.empty_like(Q)
            grid = lambda args: (triton.cdiv(S, args["BLOCK_M"]), H, B * N)
            _attention_bwd_dq[grid](
                Q,
                K,
                V,
                Bias1,
                Bias2,
                M,
                L,
                Delta,
                DQ,
                DO,
                N,
                S,
                H,
                HEAD_DIM=D,
                TAG_N=TAG_N,
                deterministic=deterministic,
            )

        DBias2: Optional[torch.Tensor] = None
        if needs_dbias2:
            DBias2 = torch.empty_like(Bias2)
            grid = lambda args: (
                triton.cdiv(S, args["BLOCK_M"]),
                triton.cdiv(S, args["BLOCK_N"]),
                B * H,
            )
            _attention_bwd_dbias2[grid](
                Q,
                K,
                V,
                Bias1,
                Bias2,
                M,
                L,
                Delta,
                DBias2,
                DO,
                N,
                S,
                H,
                HEAD_DIM=D,
                TAG_N=TAG_N,
                deterministic=deterministic,
            )
        return DQ, DK, DV, DBias1, DBias2, None


class TriAttention(torch.nn.Module):
    def __init__(self, deterministic: bool = False) -> None:
        super(TriAttention, self).__init__()
        self.deterministic = deterministic

    def forward(
        self,
        Q: torch.Tensor,
        K: torch.Tensor,
        V: torch.Tensor,
        Bias1: torch.Tensor,
        Bias2: torch.Tensor,
    ) -> torch.Tensor:
        """
        Args:
            Q: (B, S, S, H, D)
            K: (B, S, S, H, D)
            V: (B, S, S, H, D)
            Bias1: (B, S, 1, 1, S)
            Bias2: (B, 1, H, S, S)
        Returns:
            output: (B, S, S, H, D)
        """
        output = TriAttentionFunction.apply(Q, K, V, Bias1, Bias2, self.deterministic)
        return output
