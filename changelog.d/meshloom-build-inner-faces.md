# Changed

## English

- meshloom: **meshing reuses the CDT verifier's sorted face table for the final tetrahedra** when they are still the ones the verifier saw, instead of sorting them again. One pass checks that the table still matches. Refinement drops the table first, since it changes the tetrahedra. Results are unchanged.

## 한국어

- meshloom: **메시 생성은 최종 사면체가 CDT 검증기가 본 그대로이면 검증기의 정렬된 면 표를 다시 씁니다.** 다시 정렬하지 않고, 표가 아직 맞는지 한 번 훑어 확인합니다. 세분화는 사면체를 바꾸므로 그 전에 표를 버립니다. 결과는 같습니다.
