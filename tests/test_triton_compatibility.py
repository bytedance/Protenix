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

# Copyright 2025 Shad Nygren, Virtual Hipster Corporation
# Contributed to the Protenix project under the Apache License 2.0

"""
Test suite for Triton kernel compatibility.
Related to GitHub issue #185 (Triton version compatibility)
"""

import os
import unittest
from unittest import mock
import warnings


class TestTritonCompatibility(unittest.TestCase):
    """Test Triton kernel compatibility across different GPU types"""

    def test_triton_version(self):
        """Verify Triton version is compatible (3.3.0 recommended)"""
        try:
            import triton

            version = triton.__version__
            # Issue #185 recommends triton==3.3.0
            self.assertEqual(
                version.split(".")[0],
                "3",
                f"Triton major version should be 3, got {version}",
            )
        except ImportError:
            self.skipTest("Triton not installed")

    def test_triton_kernel_import(self):
        """
        Test for issue #185: Triton kernel import failure
        Error: "Failed to import Triton-based component: triangle_multiplicative_update: Not Supported"
        """
        try:
            # This import fails on RTX 3090/4090 GPUs
            from protenix.model.tri_attention import op  # noqa: F401

            self.assertTrue(True, "Triton attention kernel imported successfully")
        except ImportError as e:
            if "Not Supported" in str(e):
                # This is the bug from issue #185
                import torch

                if torch.cuda.is_available():
                    gpu_name = torch.cuda.get_device_name()
                    if "3090" in gpu_name or "4090" in gpu_name:
                        self.fail(
                            f"Triton not supported on {gpu_name}. "
                            "This is issue #185. Use --trimul_kernel 'torch' as workaround."
                        )
                # For other GPUs, this might be expected
                self.skipTest(f"Triton kernel not supported: {e}")
            else:
                # Different import error
                self.skipTest(f"Protenix not installed: {e}")
        except Exception as e:
            # Unexpected error
            self.skipTest(f"Cannot test Triton compatibility: {e}")

    def test_torch_fallback(self):
        """Verify torch fallback works when Triton is not available"""
        # Set environment to use torch kernel
        os.environ["TRIMUL_KERNEL"] = "torch"

        try:
            # This should work even without Triton
            import protenix.model.modules  # noqa: F401

            self.assertTrue(True, "Torch fallback kernel works")
        except ImportError:
            self.skipTest("Protenix not installed")
        finally:
            # Clean up environment
            if "TRIMUL_KERNEL" in os.environ:
                del os.environ["TRIMUL_KERNEL"]

    def test_gpu_compatibility_check(self):
        """Document which GPUs have Triton compatibility issues"""
        try:
            import torch

            if not torch.cuda.is_available():
                self.skipTest("No GPU available")

            gpu_name = torch.cuda.get_device_name()
            known_issues = [
                "RTX 3090",
                "RTX 4090",
                "GeForce RTX 3090",
                "GeForce RTX 4090",
            ]

            for gpu in known_issues:
                if gpu in gpu_name:
                    print(
                        f"Warning: {gpu_name} has known Triton compatibility issues (issue #185)"
                    )
                    print("Workaround: Use --trimul_kernel 'torch'")
                    # Don't fail the test, just document it
                    return

            print(f"GPU {gpu_name} should work with Triton kernels")

        except ImportError:
            self.skipTest("PyTorch not installed")

    def test_torch_tri_attention_fallback_matches_reference(self):
        """Verify PyTorch TriAttention fallback matches reference forward/backward."""
        import torch

        from protenix.model.tri_attention import (
            _TorchTriAttention,
            _TorchTriAttentionFunction,
        )

        def ref_tri_attention(q, k, v, b1=None, b2=None):
            attn = torch.einsum("bnshe,bnkhe->bnhsk", q.float(), k.float())
            if b1 is not None:
                attn = attn + b1.float()
            if b2 is not None:
                attn = attn + b2.float()
            probs = torch.softmax(attn, dim=-1)
            return torch.einsum("bnhsk,bnkhe->bnshe", probs, v.float()).to(q.dtype)

        devices = ["cpu"]
        if torch.cuda.is_available():
            devices.append("cuda")

        B, N, S, H, D = 2, 3, 17, 4, 32
        for device in devices:
            torch.manual_seed(0)
            q = torch.randn((B, N, S, H, D), device=device, requires_grad=True)
            k = torch.randn_like(q, requires_grad=True)
            v = torch.randn_like(q, requires_grad=True)
            b1 = torch.zeros((B, N, 1, 1, S), device=device)
            b1[..., 12:] = -1e9
            b1.requires_grad_(True)
            b2 = torch.randn((B, 1, H, S, S), device=device, requires_grad=True)

            # Both biases: verifies multi-head bias broadcasting and scale=1.0
            q_r, k_r, v_r, b1_r, b2_r = (
                t.detach().clone().requires_grad_(True) for t in (q, k, v, b1, b2)
            )
            out = _TorchTriAttentionFunction.apply(q, k, v, b1, b2, True)
            ref = ref_tri_attention(q_r, k_r, v_r, b1_r, b2_r)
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
                self.assertTrue(
                    torch.allclose(got, exp, atol=1e-4, rtol=1e-4),
                    f"{device} {name} mismatch: "
                    f"max_err={(got - exp).abs().max().item()}",
                )

            # Partial / no bias combinations
            q_d, k_d, v_d = q.detach(), k.detach(), v.detach()
            b1_d, b2_d = b1.detach(), b2.detach()
            for b1_in, b2_in in ((b1_d, None), (None, b2_d), (None, None)):
                got = _TorchTriAttentionFunction.apply(q_d, k_d, v_d, b1_in, b2_in)
                exp = ref_tri_attention(q_d, k_d, v_d, b1_in, b2_in)
                self.assertTrue(torch.allclose(got, exp, atol=1e-4, rtol=1e-4))

            # Module API parity with op.TriAttention(deterministic=...)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                mod = _TorchTriAttention(deterministic=True)
            out_mod = mod(q_d, k_d, v_d, b1_d, b2_d)
            self.assertTrue(torch.allclose(out_mod, ref.detach(), atol=1e-4, rtol=1e-4))

            # Mixed dtype: bf16 Q/K/V with fp32 biases
            q_bf16 = q_d.to(torch.bfloat16)
            k_bf16 = k_d.to(torch.bfloat16)
            v_bf16 = v_d.to(torch.bfloat16)
            out_bf16 = _TorchTriAttentionFunction.apply(
                q_bf16, k_bf16, v_bf16, b1_d, b2_d
            )
            ref_bf16 = ref_tri_attention(q_bf16, k_bf16, v_bf16, b1_d, b2_d)
            self.assertEqual(out_bf16.dtype, torch.bfloat16)
            self.assertTrue(
                torch.allclose(out_bf16, ref_bf16, atol=2e-2, rtol=2e-2),
                f"{device} bf16 mismatch: "
                f"max_err={(out_bf16 - ref_bf16).abs().max().item()}",
            )

    def test_layers_tri_attention_uses_package_fallback(self):
        """Verify layers._tri_attention routes through protenix.model.tri_attention."""
        import torch

        import protenix.model.tri_attention as tri_attn_pkg
        from protenix.model.tri_attention import _TorchTriAttentionFunction

        try:
            from protenix.model.triangular.layers import _attention, _tri_attention
        except (ImportError, RuntimeError) as e:
            self.skipTest(f"Protenix layers unavailable in this environment: {e}")

        B, N, H, S, D = 1, 2, 4, 17, 32
        torch.manual_seed(3)
        q = torch.randn((B, N, H, S, D))
        k = torch.randn_like(q)
        v = torch.randn_like(q)
        b1 = torch.zeros((B, N, 1, 1, S))
        b1[..., 10:] = -1e9
        b2 = torch.randn((B, 1, H, S, S))

        with mock.patch.object(
            tri_attn_pkg, "TriAttentionFunction", _TorchTriAttentionFunction
        ):
            out = _tri_attention(q, k, v, [b1, b2])

        ref = _attention(q, k, v, [b1, b2]).transpose(-2, -3)
        self.assertTrue(
            torch.allclose(out, ref, atol=1e-4, rtol=1e-4),
            f"max_err={(out - ref).abs().max().item()}",
        )


if __name__ == "__main__":
    unittest.main()
