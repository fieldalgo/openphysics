# Changed

## English

- Stored references: **the slice-6 references (C9 cavity, HS1 box via) were regenerated and now repeat bit for bit on one machine.** The generator `studies/geometry3d_slice6_reference_values.py` fixes ARPACK's start and restart vectors (`default_rng(0)`); before, C9's eigenvalues moved in the last digits from run to run, so the records could not be re-pinned. It also starts Gmsh through `gmshio.gmsh_command()`, so the `gmsh` wheel needs no PATH entry, and writes its command as `--write OUTPUT_DIR`. Both records were rebaselined with a reviewed regeneration entry: the meshes' tetrahedra counts are unchanged and the values moved by at most 1.7e-15 (C9 k²) and 5.3e-13 (HS1 Q reference) relative, the error estimates e_R by at most 3.4e-9 relative. HS1's values depend on the machine at that level; no cross-machine reproduction is claimed. The consuming tests' thresholds are unchanged. [Stored references (slice 6)](docs/packages/simcase/geometry_engine3d.md#stored-references-slice-6).

## 한국어

- 저장된 기준값: **슬라이스 6 기준값(C9 공진기, HS1 상자 비아)을 다시 생성했고, 이제 한 기계에서 비트 단위로 반복됩니다.** 생성기 `studies/geometry3d_slice6_reference_values.py`가 ARPACK의 시작·재시작 벡터를 고정합니다(`default_rng(0)`). 전에는 C9 고윳값의 마지막 자리가 실행마다 달라 기록을 다시 고정할 수 없었습니다. 또 Gmsh를 `gmshio.gmsh_command()`로 시작하므로 `gmsh` 휠에 PATH 항목이 필요 없고, 명령을 `--write OUTPUT_DIR`로 적습니다. 두 기록은 검토한 재생성 이력과 함께 rebaseline했습니다. 메시의 사면체 수는 그대로이고, 값은 상대적으로 최대 1.7e-15(C9 k²), 5.3e-13(HS1 Q 기준값), 오차 추정 e_R은 최대 3.4e-9만큼 바뀌었습니다. HS1 값은 그 수준에서 기계에 따라 달라지며, 기계 간 재현은 주장하지 않습니다. 기록을 쓰는 시험의 기준은 바꾸지 않았습니다. [저장된 참조(슬라이스 6)](packages/simcase/geometry_engine3d.md#저장된-참조슬라이스-6).
