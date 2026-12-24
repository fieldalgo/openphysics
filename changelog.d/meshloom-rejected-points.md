# Changed

## English

- `meshloom`: **meshes inside fine curved surfaces take less time.** Refinement there refuses many more points than it inserts; it now finds what each point would replace without hashing, and tests no triangle once an edge refuses the point. The last repairs stop measuring a move at the first tetrahedron that settles it. Meshes are the same to the last bit. A public NIST part with 398,284 tetrahedra took 92 s instead of 142 s on one core.

## 한국어

- `meshloom`: **촘촘한 곡면 안을 메시하는 시간이 줄었습니다.** 이런 곳에서는 넣는 점보다 거절하는 점이 훨씬 많습니다. 이제 점마다 바뀔 사면체를 해시 없이 찾고, 모서리 때문에 거절되는 점은 삼각형까지 검사하지 않습니다. 마지막 손질도 옮긴 자리가 나쁘다는 것이 드러난 첫 사면체에서 재기를 멈춥니다. 메시는 마지막 비트까지 같습니다. 사면체 398,284개인 공개 NIST 부품이 코어 하나에서 142초 대신 92초 걸렸습니다.
