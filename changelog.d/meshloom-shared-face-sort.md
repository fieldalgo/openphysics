# Changed

## English

- meshloom: **boundary recovery sorts the faces of the segment-recovered tetrahedra once** and uses that order for the subfacet check, the hull and facet recovery's complex, instead of sorting them three times. The table is dropped after facet recovery. On the synthetic fan input at 1e5 faces, facet recovery falls from about 1.43 to 0.69 s (two alternated profiled runs each). Results are unchanged.

## 한국어

- meshloom: **경계 복원은 선분 복원 뒤 사면체의 면을 한 번만 정렬합니다.** 그 순서를 subfacet 검사, hull, facet 복원의 complex에 함께 씁니다. 그동안은 세 번 정렬했습니다. 표는 facet 복원 뒤 버립니다. 면 1e5개 합성 fan 입력에서 facet 복원이 약 1.43 s에서 0.69 s로 줄었습니다(번갈아 프로파일 두 번씩). 결과는 같습니다.
