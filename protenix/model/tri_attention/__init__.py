# Copyright 2024 ByteDance and/or its affiliates.
# Copyright 2025 Shad Nygren, Virtual Hipster Corporation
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
#
# Modifications by Shad Nygren, Virtual Hipster Corporation (2025):
# - Added fallback implementation for GPUs without Triton support
# - Enables compatibility with consumer GPUs (RTX 3090/4090)
# - Falls back to PyTorch's scaled_dot_product_attention when Triton unavailable

import warnings
from typing import Optional

import torch


class _TorchTriAttentionFunction:
    """Fallback implementation using PyTorch's native scaled_dot_product_attention."""

    @staticmethod
    def apply(
        q: torch.Tensor,
        k: torch.Tensor,
        v: torch.Tensor,
        bias1: Optional[torch.Tensor] = None,
        bias2: Optional[torch.Tensor] = None,
        deterministic: bool = False,
    ) -> torch.Tensor:
        """Apply attention using PyTorch's scaled_dot_product_attention.

        Args:
            q: Query tensor of shape (B, N, S, H, D), already scaled if needed.
            k: Key tensor of shape (B, N, S, H, D).
            v: Value tensor of shape (B, N, S, H, D).
            bias1: Optional mask bias broadcastable to (B, N, H, S, S),
                typically (B, N, 1, 1, S).
            bias2: Optional pair bias broadcastable to (B, N, H, S, S),
                typically (B, 1, H, S, S).
            deterministic: Unused in PyTorch fallback; accepted for API parity.

        Returns:
            Output tensor of shape (B, N, S, H, D).
        """
        B, N, S, H, D = q.shape

        # Permute to 4D (B * N, H, S, D) for scaled_dot_product_attention
        q_4d = q.permute(0, 1, 3, 2, 4).reshape(B * N, H, S, D)
        k_4d = k.permute(0, 1, 3, 2, 4).reshape(B * N, H, S, D)
        v_4d = v.permute(0, 1, 3, 2, 4).reshape(B * N, H, S, D)

        attn_mask: Optional[torch.Tensor] = None
        if bias1 is not None and bias2 is not None:
            attn_mask = (bias1 + bias2).expand(B, N, H, S, S).reshape(B * N, H, S, S)
        elif bias1 is not None:
            if bias1.shape == (B, N, 1, 1, S):
                attn_mask = bias1.reshape(B * N, 1, 1, S)
            else:
                attn_mask = bias1.expand(B, N, H, S, S).reshape(B * N, H, S, S)
        elif bias2 is not None:
            attn_mask = bias2.expand(B, N, H, S, S).reshape(B * N, H, S, S)

        if attn_mask is not None:
            attn_mask = attn_mask.to(dtype=q_4d.dtype)

        # TriAttention callers pre-scale Q before calling apply(); pass scale=1.0
        # to avoid double-scaling by 1 / sqrt(D).
        out = torch.nn.functional.scaled_dot_product_attention(
            q_4d,
            k_4d,
            v_4d,
            attn_mask=attn_mask,
            dropout_p=0.0,
            is_causal=False,
            scale=1.0,
        )

        return out.reshape(B, N, H, S, D).permute(0, 1, 3, 2, 4)


class _TorchTriAttention(torch.nn.Module):
    """Fallback TriAttention module using PyTorch."""

    def __init__(self, deterministic: bool = False) -> None:
        super().__init__()
        self.deterministic = deterministic
        warnings.warn(
            f"Triton not available ({_triton_error}). Using PyTorch fallback for attention. "
            "This may impact performance but maintains functionality.",
            UserWarning,
            stacklevel=2,
        )

    def forward(
        self,
        q: torch.Tensor,
        k: torch.Tensor,
        v: torch.Tensor,
        bias1: Optional[torch.Tensor] = None,
        bias2: Optional[torch.Tensor] = None,
        deterministic: Optional[bool] = None,
    ) -> torch.Tensor:
        det = self.deterministic if deterministic is None else deterministic
        return _TorchTriAttentionFunction.apply(q, k, v, bias1, bias2, det)


_triton_error = ""

try:
    # Try to import Triton implementation
    import triton  # noqa: F401

    from protenix.model.tri_attention.op import TriAttention, TriAttentionFunction

    TRITON_AVAILABLE = True
except (ImportError, RuntimeError, AssertionError) as e:
    # Triton not available or not supported on this GPU / CPU-only build
    TRITON_AVAILABLE = False
    _triton_error = str(e)
    TriAttentionFunction = _TorchTriAttentionFunction
    TriAttention = _TorchTriAttention

__all__ = ["TriAttention", "TriAttentionFunction", "TRITON_AVAILABLE"]
