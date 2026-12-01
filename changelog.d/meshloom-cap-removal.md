# Changed

## English

- `meshloom`: **after the improvement passes, a cap between two nearly flat input triangles is removed where it can be.** A cap is a sliver inside the domain with exactly two faces on the boundary, sharing an edge where they fold by less than 15° from flat; no flip removes it. The ring of its other edge, or that ring and one layer around it, is replaced by the star of one new volume point when every new tetrahedron is positive by exact orient3d, the worst shape rises and V7's bound holds. The boundary does not change, and a mesh without a cap is the same bit for bit. On a nearly flat 100,000-triangle readiness terrain (ratio 2) the tetrahedra below 1° go from 30 to 15 and the smallest dihedral angle from 0.011° to 0.79°. New `stats` keys `cap_targets`, `cap_removals` and `cap_layers`. [meshloom overview](docs/packages/meshloom/overview.md#kernel-building-blocks).

## 한국어

- `meshloom`: **메시 개선 단계 뒤, 거의 평평한 입력 삼각형 둘 사이의 덮개를 지울 수 있으면 지웁니다.** 덮개는 도메인 안의 sliver로, 경계 위의 면이 정확히 둘이고 그 둘이 공유한 변에서 평면으로부터 15° 미만으로 접힌 사면체입니다. flip으로는 지워지지 않습니다. 그 나머지 변의 고리, 또는 그 고리와 둘레 한 겹을 새 부피 점 하나의 별로 바꾸며, 새 사면체가 모두 정확한 orient3d로 양수이고 최악의 모양이 오르고 V7의 한도를 지킬 때만 바꿉니다. 경계는 바뀌지 않고, 덮개가 없는 메시는 비트까지 같습니다. 거의 평평한 삼각형 100,000개의 readiness 지형(비 2)에서 1° 미만 사면체는 30개에서 15개로, 최소 이면각은 0.011°에서 0.79°로 바뀝니다. 새 `stats` 키 `cap_targets`, `cap_removals`, `cap_layers`. [meshloom 개요](packages/meshloom/overview.md#커널-구성-요소).
