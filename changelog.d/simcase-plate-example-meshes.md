# Changed

## English

- `simcase`: **two plate examples use finer meshes**, so that they do not raise the new `W-PLATE-MESH`. `plate_mindlin_square` has 32 × 32 cells instead of 16 × 16: largest deflection 0.7182 → 0.6992 mm. `plate_shear_buckling` has 48 × 32 instead of 24 × 16: load factors 11.092 and 12.311 → 11.380 and 12.653, reversed −3.701 → −3.647.

## 한국어

- `simcase`: **판 예제 둘의 메시를 더 곱게 했습니다.** 새 경고 `W-PLATE-MESH`가 나지 않게 하려는 것입니다. `plate_mindlin_square`는 16 × 16칸에서 32 × 32칸으로: 가장 큰 처짐 0.7182 → 0.6992 mm. `plate_shear_buckling`은 24 × 16칸에서 48 × 32칸으로: 하중 배수 11.092, 12.311 → 11.380, 12.653, 뒤집은 하중 −3.701 → −3.647.
