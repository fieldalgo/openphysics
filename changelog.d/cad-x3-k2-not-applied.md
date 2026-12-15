# Changed

## English

- `simcase`: **CAD case X3a (NIST CTC-05) no longer holds X3 to K2's quality floor, and records its smallest V / h³ per size instead.** The floor of 1e-6 is met at h 8 mm only (1.85e-6). The values are 9.61e-7 at h 10, 1.31e-7 at h 12, 6.73e-8 at h 15 and 1.08e-7 at h 20, and every size meshes (stage 7c section 3.3). These are measurements, not bounds, together with the tetrahedra, the mesh volume's shortfall against OCCT and the worker's replay time. The case also states the replay-for-meshing limit of 30.935 s for this file. The part runner's mesh step takes `k2: "not_applied"` for this. [CAD part acceptance](docs/packages/simcase/cad_part_acceptance.md).

## 한국어

- `simcase`: **CAD 사례 X3a(NIST CTC-05)는 X3에 K2 품질 바닥을 적용하지 않고, 크기마다 가장 작은 V / h³을 기록합니다.** 바닥 1e-6은 h 8 mm에서만 충족됩니다(1.85e-6). 값은 h 10에서 9.61e-7, h 12에서 1.31e-7, h 15에서 6.73e-8, h 20에서 1.08e-7이고, 모든 크기에서 메시가 만들어집니다(7c단계 3.3절). 이 값들은 사면체 수, OCCT 대비 메시 부피 부족분, 작업기 replay 시간과 함께 한도가 아니라 측정값입니다. 이 사례는 이 파일의 메시용 replay 한도 30.935 s도 적습니다. 부품 실행기의 메시 단계는 이를 위해 `k2: "not_applied"`를 받습니다. [CAD 부품 인수](packages/simcase/cad_part_acceptance.md).
