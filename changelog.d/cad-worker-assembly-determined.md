# Added

## English

- Studio CAD: before meshing an assembly, the CAD worker refuses one that its constraints do not determine with `CAD_ASSEMBLY_CONSTRAINTS` `{degrees_of_freedom, free, conflicting, redundant}`. It uses the same diagnostics as Studio, from the stored placements, before it checks the placement residuals. [Docs](docs/packages/simcase/cad_document_v13.md#5-assembly-constraints).

## 한국어

- Studio CAD: CAD 작업기가 조립체를 메시하기 전에, 구속으로 정해지지 않은 조립체를 `CAD_ASSEMBLY_CONSTRAINTS` `{degrees_of_freedom, free, conflicting, redundant}`로 거부합니다. Studio와 같은 진단을 저장된 배치에서 쓰며, 배치 잔차보다 먼저 확인합니다. [문서](packages/simcase/cad_document_v13.md#5-조립-구속).
