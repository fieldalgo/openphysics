# Fixed

## English

- `galerkin`, `simcase`: **the harmonic and transient responses of slender bodies are no longer refused when they are right.** The rounding of the assembled stiffness alone failed their equilibrium checks: from a length/thickness of 200 in time and 1500 in frequency on 40 cells, and at 50 on a mesh of 300 cells along. Such solves are now corrected against the element stresses, 1e-9 of the displacement or better, and report what is left in `rounding_correction`. Solves that passed the checks keep their result bit for bit. A corrected path takes about 5 times as long. Close to an undamped resonance a harmonic response can still be up to 4e-3 wrong without a sign of it. [Harmonic](docs/packages/galerkin/structural_harmonic3d.md#slender-bodies), [transient](docs/packages/galerkin/structural_transient3d.md#slender-bodies).

## 한국어

- `galerkin`, `simcase`: **가늘고 긴 물체의 조화·과도 응답이 맞는데도 거부되던 것을 고쳤습니다.** 조립한 강성의 반올림만으로 평형 확인에 걸렸습니다. 40칸 막대에서 과도 응답은 길이/두께 200부터, 조화 응답은 1500부터였고, 길이 방향이 300칸인 메시에서는 50에서도 걸렸습니다. 이제 이런 풀이는 요소 응력을 기준으로 변위의 1e-9보다 정확하게 보정하고, 남은 크기를 `rounding_correction`에 적습니다. 확인을 통과하던 풀이의 결과는 비트까지 그대로입니다. 보정한 경로는 시간이 약 5배 걸립니다. 무감쇠 공진 바로 옆의 조화 응답은 여전히 말없이 최대 4e-3 틀릴 수 있습니다. [조화](packages/galerkin/structural_harmonic3d.md#가늘고-긴-물체), [과도](packages/galerkin/structural_transient3d.md#가늘고-긴-물체).
