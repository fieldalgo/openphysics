# Changed

## English

- meshloom: **the CDT verifier reuses the sorted face table that facet recovery leaves** instead of sorting the faces of all tetrahedra again (28.5M entries on the synthetic fan input at 3e5 faces). Recovery keeps its surviving tetrahedra's entries in order and merges in the sorted faces of the tetrahedra it added, which gives the same array. Meshes are unchanged.

## 한국어

- meshloom: **CDT 검증기가 면 복원이 남긴 정렬된 면 표를 다시 씁니다.** 그동안은 모든 사면체의 면을 다시 정렬했습니다(면 3e5개 합성 fan 입력에서 2,850만 항목). 복원은 살아남은 사면체의 항목 순서를 지키고, 새로 만든 사면체의 면만 정렬해 끼워 넣으므로 같은 배열이 됩니다. 메시는 같습니다.
