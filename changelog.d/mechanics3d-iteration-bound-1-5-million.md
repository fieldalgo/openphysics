# Changed

## English

- `simcase`: **`mechanics.thermoelastic3d` and `mechanics.elasticity3d` take up to 1,500,000 displacement unknowns** (3 × nodes) instead of 340,000, and up to 820,000 ten-node unknowns at `element_order: 2` instead of 340,000. The bounds keep their rule (the compact cube's ladder on the meshloom and extrude routes, the iteration alone, peak memory within 4,096 MiB and the elastic solve within 1,800 s, rounded down to two significant figures), measured again on Linux x86_64 with galerkin's P1 assembly by chunks: 1,597,632 unknowns peak at 4,063 MiB (343,332 now take 993 MiB, 3,934 MiB before), and the ten-node cube at 821,868 unknowns at 3,194 MiB and 1,346 s. Above 600,000 tetrahedra a document needs `mesh.element_count_limit` raised to reach them. `simcase.mechanics3d.MAXIMUM_UNKNOWNS` is now 1,500,000 and `MAXIMUM_UNKNOWNS_P2` 820,000; the factored bounds (100,000 and 76,000) do not change. [Limitations](docs/packages/simcase/mechanics_thermoelastic3d.md#limitations).

## 한국어

- `simcase`: **`mechanics.thermoelastic3d`와 `mechanics.elasticity3d`가 변위 미지수(3 × 절점) 340,000개 대신 1,500,000개까지 받습니다.** `element_order: 2`에서는 10절점 미지수 340,000개 대신 820,000개까지입니다. 상한의 규칙은 그대로이고(meshloom·extrude 경로의 꽉 찬 정육면체 단계, 반복만, 최대 메모리 4,096 MiB와 탄성 풀이 1,800초 이내, 두 자리로 내림), galerkin의 P1 청크 조립 뒤 Linux x86_64에서 다시 쟀습니다: 미지수 1,597,632개가 최대 4,063 MiB(343,332개는 이제 993 MiB, 전에는 3,934 MiB), 10절점 정육면체 821,868개가 3,194 MiB·1,346초. 사면체가 600,000개를 넘으면 문서가 이 상한에 닿으려면 `mesh.element_count_limit`을 올려야 합니다. `simcase.mechanics3d.MAXIMUM_UNKNOWNS`는 이제 1,500,000, `MAXIMUM_UNKNOWNS_P2`는 820,000이고, 분해 상한(100,000과 76,000)은 바뀌지 않습니다. [한계](packages/simcase/mechanics_thermoelastic3d.md#한계).
