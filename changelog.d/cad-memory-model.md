# Added

## English

- Studio CAD: the **memory model of a solve** (CAD document version 12, draft): `cad_limits.memory_mb` gives the expected peak memory as 145 MB plus 1.851, 2.493, 3.262 or 9.061 MB per 1,000 tetrahedra for steady heat, transient heat, electric and structural solves, plus a transient solve's history beyond 10 steps. Before meshing, the expected tetrahedra are taken 1.85 times and the nodes 0.35 per tetrahedron. The 66 calibration runs are committed and every one is at or below its model; the 145 MB base covers CI's runner (AMD EPYC 9V74), where every run measured 17 to 22 MB more than on the calibration's Intel processor. The default limit is 8,192 MB, which `OPENPHYSICS_CAD_MEMORY_LIMIT_MB` can change.

## 한국어

- Studio CAD: **풀이 메모리 모형** 추가(CAD 문서 버전 12 초안). `cad_limits.memory_mb`는 예상 최대 메모리를 145 MB에 사면체 1,000개당 정상 열 1.851, 과도 열 2.493, 전기 3.262, 구조 9.061 MB를 더하고, 과도 풀이는 10걸음을 넘는 이력을 더한 값으로 줍니다. 메시 전에는 예상 사면체를 1.85배로, 절점을 사면체당 0.35로 잡습니다. 보정 실행 66개를 함께 커밋했고, 모두 모형 이하입니다. 기저 145 MB는 CI 러너(AMD EPYC 9V74)도 덮습니다. 그곳에서는 모든 실행이 보정에 쓴 Intel 프로세서보다 17에서 22 MB 많았습니다. 기본 한도는 8,192 MB이며 `OPENPHYSICS_CAD_MEMORY_LIMIT_MB`로 바꿀 수 있습니다.
