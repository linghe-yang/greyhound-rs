# GreyHound in Rust

**Important Notice**: This crate is a prototype implementation of the GreyHound protocol and is not suitable for production use. It has not been thoroughly tested or audited for sufficient robustness and security. Use it only for research or experimental purposes.

## Overview

The `greyhound` crate implements the GreyHound protocol, a cryptographic scheme for committing to and evaluating polynomials over the polynomial ring \( \mathbb{Z}_q[x]/(x^N + 1) \). This crate provides functionalities for setting up public parameters, generating polynomial commitments, evaluating polynomials at specific points, and verifying the correctness of evaluations using zero-knowledge proofs.

The implementation relies on the polynomial ring \( \mathbb{Z}_q[x]/(x^N + 1) \), where the parameters \( Q \) (the modulus) and \( N \) (the degree of the polynomial ring) are fixed to the values defined in the `crystals_dilithium` cryptographic library. This ensures compatibility with the Dilithium signature scheme and leverages its optimized parameters for security and efficiency.

## Features

- **Setup**: Generate public parameters for the GreyHound protocol, including matrices \( A \), \( B \), and \( D \), and gadget decomposition bases \( b_0 \) and \( b_1 \).
- **Commit**: Create a commitment to a polynomial (coefficients in \(\mathbb{R}_q\)) with degree no more than \( M = m \cdot r \), returning a commitment vector and decommitment state.
- **Evaluate**: Compute the evaluation \( f(x) \) at a point \( x \in \mathbb{Z}_q \) and generate a zero-knowledge proof of correctness.
- **Verify**: Verify the evaluation proof to ensure the correctness of \( f(x) \) for a given commitment and evaluation point.

## Polynomial Ring Parameters

The polynomial ring used in this crate is \( \mathbb{Z}_q[x]/(x^N + 1) \), where:
- \( Q \) is the modulus, fixed to the value defined in `crystals_dilithium`.
- \( N \) is the degree of the polynomial ring, also fixed to the value defined in `crystals_dilithium`.

These parameters ensure that the cryptographic operations are performed in a ring compatible with the Dilithium signature scheme, providing a balance between security and computational efficiency.

## References

- Nguyen, N. K., & Seiler, G. (2024). GreyHound: Fast polynomial commitments from lattices. In *Annual International Cryptology Conference* (pp. 243–275). Cham: Springer Nature Switzerland.

## License

This crate is licensed under the MIT License. See the [LICENSE](LICENSE) file for details.