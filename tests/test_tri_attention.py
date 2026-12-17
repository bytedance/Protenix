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

import torch


def _ref_tri_attention(
    q: torch.Tensor,
    k: torch.Tensor,
    v: torch.Tensor,
    bias1: torch.Tensor,
    bias2: torch.Tensor,
) -> torch.Tensor:
    qh = q.transpose(-2, -3).float()
    kh = k.transpose(-2, -3).float()
    vh = v.transpose(-2, -3).float()
    logits = torch.matmul(qh, kh.transpose(-1, -2)) + bias1.float() + bias2.float()
    probs = torch.softmax(logits, dim=-1)
    return torch.matmul(probs, vh).transpose(-2, -3).to(q.dtype)


class TestTriAttentionTriton(unittest.TestCase):
    """Correctness and regression tests for Triton TriAttention kernels (#379)."""

    def setUp(self) -> None:
        if not torch.cuda.is_available():
            self.skipTest("CUDA is required for TriAttention Triton tests")
        try:
            from protenix.model.tri_attention import TRITON_AVAILABLE
            from protenix.model.tri_attention.op import TriAttentionFunction
        except ImportError as exc:
            self.skipTest(f"Triton TriAttention unavailable: {exc}")
        if not TRITON_AVAILABLE:
            self.skipTest("Triton is not available")
        self.fn = TriAttentionFunction

    def test_forward_large_negative_bias_non_multiple_s(self) -> None:
        """OOB key columns must use -inf, not -1e6, when Bias1 uses -1e9 mask."""
        B, N, H, D = 1, 2, 4, 32
        for S in (17, 32, 33, 65):
            q = torch.zeros((B, N, S, H, D), device="cuda", dtype=torch.float32)
            k = torch.zeros_like(q)
            v = torch.ones_like(q)
            b1 = torch.full((B, N, 1, 1, S), -1e9, device="cuda", dtype=torch.float32)
            b2 = torch.zeros((B, 1, H, S, S), device="cuda", dtype=torch.float32)

            out = self.fn.apply(q, k, v, b1, b2, True)
            ref = _ref_tri_attention(q, k, v, b1, b2)
            self.assertTrue(torch.allclose(out, ref, atol=1e-5, rtol=1e-5), f"S={S}")

    def test_backward_no_nan_with_large_negative_bias_non_multiple_s(self) -> None:
        """Backward DQ/DK/DV/DBias2 must mask OOB columns and produce no NaNs."""
        B, N, H, D = 1, 2, 4, 32
        for S in (17, 32, 33, 65):
            for bias_val in (-100.0, -1e9):
                torch.manual_seed(0)
                q = torch.randn(
                    (B, N, S, H, D),
                    device="cuda",
                    dtype=torch.float32,
                    requires_grad=True,
                )
                k = torch.randn_like(q, requires_grad=True)
                v = torch.randn_like(q, requires_grad=True)
                b1 = torch.full(
                    (B, N, 1, 1, S), bias_val, device="cuda", dtype=torch.float32
                )
                b2 = torch.randn(
                    (B, 1, H, S, S),
                    device="cuda",
                    dtype=torch.float32,
                    requires_grad=True,
                )
                do = torch.randn_like(q)

                out = self.fn.apply(q, k, v, b1, b2, True)
                out.backward(do)

                q_r, k_r, v_r, b2_r = (
                    t.detach().clone().requires_grad_(True) for t in (q, k, v, b2)
                )
                ref = _ref_tri_attention(q_r, k_r, v_r, b1, b2_r)
                ref.backward(do)

                for name, got, exp in (
                    ("O", out, ref),
                    ("DQ", q.grad, q_r.grad),
                    ("DK", k.grad, k_r.grad),
                    ("DV", v.grad, v_r.grad),
                    ("DBias2", b2.grad, b2_r.grad),
                ):
                    self.assertFalse(
                        got.isnan().any().item(),
                        f"{name} has NaN for S={S}, bias={bias_val}",
                    )
                    self.assertTrue(
                        torch.allclose(got, exp, atol=1e-3, rtol=1e-3),
                        f"{name} mismatch for S={S}, bias={bias_val}: "
                        f"max_err={(got - exp).abs().max().item()}",
                    )

    def test_backward_dbias1_requires_grad_and_no_grad(self) -> None:
        """DBias1 must match reference when requires_grad=True and be None otherwise."""
        B, N, H, D = 2, 3, 4, 32
        for S in (17, 32, 37):
            torch.manual_seed(S)
            q = torch.randn(
                (B, N, S, H, D), device="cuda", dtype=torch.float32, requires_grad=True
            )
            k = torch.randn_like(q, requires_grad=True)
            v = torch.randn_like(q, requires_grad=True)
            b1 = torch.randn(
                (B, N, 1, 1, S), device="cuda", dtype=torch.float32, requires_grad=True
            )
            b2 = torch.randn(
                (B, 1, H, S, S), device="cuda", dtype=torch.float32, requires_grad=True
            )
            do = torch.randn_like(q)

            out = self.fn.apply(q, k, v, b1, b2, True)
            out.backward(do)

            q_r, k_r, v_r, b1_r, b2_r = (
                t.detach().clone().requires_grad_(True) for t in (q, k, v, b1, b2)
            )
            ref = _ref_tri_attention(q_r, k_r, v_r, b1_r, b2_r)
            ref.backward(do)

            self.assertIsNotNone(b1.grad)
            self.assertTrue(
                torch.allclose(b1.grad, b1_r.grad, atol=1e-3, rtol=1e-3),
                f"DBias1 mismatch for S={S}: "
                f"max_err={(b1.grad - b1_r.grad).abs().max().item()}",
            )

            # When Bias1 does not require grad, grad must stay None.
            q2 = q.detach().clone().requires_grad_(True)
            k2 = k.detach().clone().requires_grad_(True)
            v2 = v.detach().clone().requires_grad_(True)
            b1_ng = b1.detach().clone()
            b2_2 = b2.detach().clone().requires_grad_(True)
            self.fn.apply(q2, k2, v2, b1_ng, b2_2, True).backward(do)
            self.assertIsNone(b1_ng.grad)

    def test_backward_non_contiguous_do(self) -> None:
        """Non-contiguous DO (stride-0 from .sum() and strided views) must work."""
        B, N, S, H, D = 1, 2, 33, 4, 32
        torch.manual_seed(42)
        for mode in ("sum", "strided_view"):
            q = torch.randn(
                (B, N, S, H, D), device="cuda", dtype=torch.float32, requires_grad=True
            )
            k = torch.randn_like(q, requires_grad=True)
            v = torch.randn_like(q, requires_grad=True)
            b1 = torch.randn(
                (B, N, 1, 1, S), device="cuda", dtype=torch.float32, requires_grad=True
            )
            b2 = torch.randn(
                (B, 1, H, S, S), device="cuda", dtype=torch.float32, requires_grad=True
            )
            q_r, k_r, v_r, b1_r, b2_r = (
                t.detach().clone().requires_grad_(True) for t in (q, k, v, b1, b2)
            )

            out = self.fn.apply(q, k, v, b1, b2, True)
            ref = _ref_tri_attention(q_r, k_r, v_r, b1_r, b2_r)

            if mode == "sum":
                out.sum().backward()
                ref.sum().backward()
            else:
                do = torch.randn(
                    (B, N, H, S, D), device="cuda", dtype=torch.float32
                ).transpose(-2, -3)
                self.assertFalse(do.is_contiguous())
                out.backward(do)
                ref.backward(do)

            for name, got, exp in (
                ("DQ", q.grad, q_r.grad),
                ("DK", k.grad, k_r.grad),
                ("DV", v.grad, v_r.grad),
                ("DBias1", b1.grad, b1_r.grad),
                ("DBias2", b2.grad, b2_r.grad),
            ):
                self.assertTrue(
                    torch.allclose(got, exp, atol=1e-3, rtol=1e-3),
                    f"{name} mismatch ({mode}): "
                    f"max_err={(got - exp).abs().max().item()}",
                )

    def test_fully_masked_neg_inf_row_no_nan(self) -> None:
        """All -inf bias rows must produce zero output and zero gradients without NaN."""
        B, N, S, H, D = 1, 1, 19, 4, 32
        torch.manual_seed(7)
        q = torch.randn(
            (B, N, S, H, D), device="cuda", dtype=torch.float32, requires_grad=True
        )
        k = torch.randn_like(q, requires_grad=True)
        v = torch.randn_like(q, requires_grad=True)
        b1 = torch.full(
            (B, N, 1, 1, S), float("-inf"), device="cuda", dtype=torch.float32
        )
        b2 = torch.zeros(
            (B, 1, H, S, S), device="cuda", dtype=torch.float32, requires_grad=True
        )
        out = self.fn.apply(q, k, v, b1, b2, True)
        out.backward(torch.ones_like(out))

        self.assertTrue(torch.all(out == 0.0).item())
        for name, grad in (
            ("DQ", q.grad),
            ("DK", k.grad),
            ("DV", v.grad),
            ("DBias2", b2.grad),
        ):
            self.assertFalse(grad.isnan().any().item(), f"{name} contains NaN")
            self.assertTrue(torch.all(grad == 0.0).item(), f"{name} is not zero")

    def test_mixed_padding_mask_neg_1e9(self) -> None:
        """Verify mixed 0/-1e9 and fully padded -1e9 rows match reference."""
        B, N, S, H, D = 1, 4, 19, 4, 32
        torch.manual_seed(17)
        q = torch.randn(
            (B, N, S, H, D), device="cuda", dtype=torch.float32, requires_grad=True
        )
        k = torch.randn_like(q, requires_grad=True)
        v = torch.randn_like(q, requires_grad=True)
        b1 = torch.zeros((B, N, 1, 1, S), device="cuda", dtype=torch.float32)
        b1[:, :2, :, :, 11:] = -1e9
        b1[:, 2:, :, :, :] = -1e9
        b2 = torch.randn(
            (B, 1, H, S, S), device="cuda", dtype=torch.float32, requires_grad=True
        )
        q_r, k_r, v_r, b2_r = (
            t.detach().clone().requires_grad_(True) for t in (q, k, v, b2)
        )

        out = self.fn.apply(q, k, v, b1, b2, True)
        ref = _ref_tri_attention(q_r, k_r, v_r, b1, b2_r)
        do = torch.randn_like(out)
        out.backward(do)
        ref.backward(do)

        for name, got, exp in (
            ("O", out, ref),
            ("DQ", q.grad, q_r.grad),
            ("DK", k.grad, k_r.grad),
            ("DV", v.grad, v_r.grad),
            ("DBias2", b2.grad, b2_r.grad),
        ):
            self.assertFalse(got.isnan().any().item(), f"{name} has NaN")
            self.assertTrue(
                torch.allclose(got, exp, atol=1e-3, rtol=1e-3),
                f"{name} mismatch: max_err={(got - exp).abs().max().item()}",
            )

    def test_bfloat16_and_float16_non_multiple_s(self) -> None:
        """Verify bfloat16 and float16 forward/backward on non-multiple S."""
        B, N, S, H, D = 1, 2, 19, 4, 32
        for dtype, atol, rtol, max_mean_err in (
            (torch.bfloat16, 1.5e-1, 3e-2, 2e-2),
            (torch.float16, 2e-2, 1e-2, 2e-3),
        ):
            torch.manual_seed(11)
            q = torch.randn(
                (B, N, S, H, D), device="cuda", dtype=dtype, requires_grad=True
            )
            k = torch.randn_like(q, requires_grad=True)
            v = torch.randn_like(q, requires_grad=True)
            b1 = torch.zeros(
                (B, N, 1, 1, S), device="cuda", dtype=dtype, requires_grad=True
            )
            b2 = torch.randn(
                (B, 1, H, S, S), device="cuda", dtype=dtype, requires_grad=True
            )
            q_r, k_r, v_r, b1_r, b2_r = (
                t.detach().clone().requires_grad_(True) for t in (q, k, v, b1, b2)
            )

            out = self.fn.apply(q, k, v, b1, b2, True)
            ref = _ref_tri_attention(q_r, k_r, v_r, b1_r, b2_r)
            do = torch.randn_like(out)
            out.backward(do)
            ref.backward(do)

            for name, got, exp in (
                ("O", out, ref),
                ("DQ", q.grad, q_r.grad),
                ("DK", k.grad, k_r.grad),
                ("DV", v.grad, v_r.grad),
                ("DBias1", b1.grad, b1_r.grad),
                ("DBias2", b2.grad, b2_r.grad),
            ):
                self.assertFalse(got.isnan().any().item(), f"{dtype} {name} NaN")
                self.assertTrue(
                    torch.allclose(got, exp, atol=atol, rtol=rtol),
                    f"{dtype} {name} mismatch: "
                    f"max_err={(got - exp).abs().max().item()}",
                )
                mean_err = (got.float() - exp.float()).abs().mean().item()
                self.assertLess(
                    mean_err,
                    max_mean_err,
                    f"{dtype} {name} mean error too high: {mean_err}",
                )


if __name__ == "__main__":
    unittest.main()
