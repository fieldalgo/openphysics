# Changed

## English

- `galerkin`, `simcase`: **laminates of very unequal plies keep their digits, and all laminate answers change in the last digits.** The section's A, B, D and thermal resultants are now computed from each ply's thickness and middle, not from the heights of its faces. A stiff film of 1e-6 of the thickness on a core 1e12 times softer had bending answers 5e-5 off without a sign; the section is now right to 4e-10.
  - **Values change:** static answers of ordinary laminates by about 1e-15, frequencies and buckling loads by up to 6e-11, as other rounding does. For a steel film on rubber (0.1 % of the thickness) static answers change by 4e-12 and buckling loads by 2e-9.
  - [Validation](docs/packages/galerkin/laminated_plate.md#validation).

## 한국어

- `galerkin`, `simcase`: **겹의 성질이 아주 다른 적층도 자릿수를 지키며, 모든 적층 답의 마지막 자리가 바뀝니다.** 단면의 A, B, D와 열 합력을 겹의 면 높이가 아니라 두께와 가운데 높이로 셈합니다. 두께의 1e-6인 단단한 막이 1e12배 무른 심 위에 있으면 굽힘 답이 아무 표시 없이 5e-5 틀렸는데, 이제 단면이 4e-10까지 맞습니다.
  - **값이 바뀜:** 보통 적층의 정적 답은 1e-15쯤, 진동수와 좌굴 하중은 6e-11까지 바뀌며, 다른 반올림이 움직이는 만큼입니다. 고무 위의 강철 막(두께의 0.1 %)은 정적 답이 4e-12, 좌굴 하중이 2e-9 바뀝니다.
  - [검증](packages/galerkin/laminated_plate.md#검증).
