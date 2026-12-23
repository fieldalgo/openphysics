# Added

## English

- Studio CAD worker: **`defeature` removes small holes, fillets and chamfers by size.** The worker finds each group on the body as it is, in face order:
  - a hole is a ring of cylinder faces on one axis closed by whole circles at both ends, with its floor when it is blind, and the material outside the cylinder (the outward normals of the wall's mesh triangles point toward the axis; a boss, with them pointing away, is not taken);
  - a fillet is a cylinder or torus face tangent to two faces that are not small blends themselves, by the kernel's own tangency test (0.5° at eight stations of each edge), with its corner faces; fillets that touch are one group, since the kernel removes such a chain whole;
  - a chamfer is a planar face between two planar, non-parallel neighbours, leaning toward both, whose width between its two long edges is at most the size.

  The groups that `keep` does not hold go in one kernel face deletion. When the kernel refuses, the groups go by halving, in face order, on the body as it is after each deletion: a set in one deletion, halved where the kernel refuses, down to the groups it refuses alone. Each deletion is checked (one piece, valid, sources carried). Any group that fails is named in `failed`, and the defeature is refused with `CAD_DEFEATURE` `kernel`. `complete` is false when the request's time limit, less 2 s, ran out first. Which groups go depends only on the body and the sizes, never on time. With the named groups added to `keep`, the next replay removes the rest. On the NIST MBE PMI parts at 5 mm this removes 109 of 129 groups, where one deletion for all of them removed 55. More than 500 faces is `too_many`, and a size above the body's box diagonal is `CAD_RANGE`. The model reply lists each defeature under its body (`bodies[i].defeatures`: `id`, `groups`, `params`). Neighbours keep their references, and removed faces lose theirs.

  New tests use a plate whose volumes follow from construction: holes of 2, 3, 4 (blind) and 6 mm, fillets of 1 and 2 mm, and a 1 mm chamfer. They check the exact volume after removal, a kept group, a boss, the outer wall of a ring part (not a hole), a chamfered hole named in `failed` and the rest removed once it is kept, the range check and a 504-face refusal. On a 500-hole plate, the defeature takes 0.65 s. [CAD document version 16](docs/packages/simcase/cad_document_v16.md).

## 한국어

- Studio CAD 작업기: **`defeature`가 작은 구멍·필렛·모따기를 크기로 찾아 없앱니다.** 작업기는 몸체를 지금 모습 그대로, 면 순서대로 읽어 묶음을 찾습니다.
  - 구멍: 한 축 위의 원기둥 면 고리로, 양 끝이 온전한 원으로 닫혀 있습니다. 막힌 구멍이면 바닥도 함께 묶습니다. 재료는 원기둥 바깥에 있습니다(벽 메시 삼각형의 바깥 법선이 축을 향함). 법선이 축 반대쪽을 향하는 보스는 고르지 않습니다.
  - 필렛: 작은 블렌드가 아닌 두 면에 접하는 원기둥이나 토러스 면이며, 모서리 면도 함께 묶습니다. 접함은 커널 자체의 판정(모서리마다 여덟 곳에서 0.5°)으로 정합니다. 서로 닿는 필렛은 한 묶음입니다. 커널이 그런 사슬을 통째로 지우기 때문입니다.
  - 모따기: 평행하지 않은 두 평면 이웃 사이에서 두 이웃 쪽으로 기운 평면입니다. 두 긴 모서리 사이의 폭이 크기 이하여야 합니다.

  `keep`이 잡지 않은 묶음은 커널의 면 삭제 한 번으로 지웁니다. 커널이 거부하면, 면 순서대로 지운 뒤의 몸체 위에서 반씩 나눠 지웁니다. 한 번에 지우다가 거부되면 반으로 나누고, 혼자서도 거부되는 묶음까지 내려갑니다. 지울 때마다 한 덩어리인지, 유효한지, 출처가 이어지는지 검사합니다. 실패한 묶음은 모두 `failed`에 담아 `CAD_DEFEATURE` `kernel`로 거부합니다. 요청의 시간 한도에서 2초를 뺀 시간이 먼저 끝나면 `complete`가 false입니다. 어느 묶음이 지워지는지는 몸체와 크기로만 정해지고 시간에 따라 달라지지 않습니다. 그 묶음을 `keep`에 넣으면 다음 재생은 나머지를 지웁니다. NIST MBE PMI 부품에서 5 mm로 129묶음 중 109를 지웁니다(한 번에 모두 지우던 방식은 55). 500면을 넘으면 `too_many`, 크기가 몸체 상자 대각선보다 크면 `CAD_RANGE`입니다. 모델 응답은 몸체마다 defeature를 나열합니다(`bodies[i].defeatures`: `id`, `groups`, `params`). 이웃 면은 참조를 지키고, 지운 면은 참조를 잃습니다.

  새 시험은 부피가 만든 방식에서 바로 나오는 판을 씁니다. 2, 3, 4(막힘), 6 mm 구멍, 1·2 mm 필렛, 1 mm 모따기가 있습니다. 지운 뒤의 정확한 부피, 남긴 묶음, 보스, 고리 부품의 바깥 벽(구멍 아님), `failed`에 이름이 오르고 남기면 나머지가 지워지는 모따기 구멍, 범위 검사, 504면 거부를 확인합니다. 구멍 500개짜리 판에서 defeature는 0.65초 걸립니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md).
