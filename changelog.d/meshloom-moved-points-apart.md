# Fixed

## English

- `meshloom`: **a point moved off a locked surface is no longer put almost on top of another**, when another place is found. On a public CAD part at 1/33 of its diagonal two such points were 0.0006 mm apart; the mesher then filled the space round them with tiny tetrahedra and the part was refused with "fails its sliver check". It meshes now, with 500,217 tetrahedra.

## 한국어

- `meshloom`: **잠긴 표면에서 옮기는 점을, 다른 자리가 있으면 이제 다른 점에 거의 겹쳐 놓지 않습니다.** 공개 CAD 부품 하나를 대각선의 1/33 크기로 메시하면 그런 두 점이 0.0006 mm 떨어져 있었습니다. 메셔가 그 둘레를 아주 작은 사면체로 채워 "fails its sliver check"로 거부됐는데, 이제 사면체 500,217개로 메시됩니다.
