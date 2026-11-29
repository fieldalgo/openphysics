# Changed

## English

- meshloom: **boundary recovery and the CDT verifier check that every subfacet is a face by one pass over the sorted face table** instead of a binary search per subfacet. Recovery sorts the subfacets once and merges them with the table. The verifier compares two counts it already has and searches only when they differ, to name the missing subfacet as before. Results and messages are unchanged.

## 한국어

- meshloom: **경계 복원과 CDT 검증기는 모든 subfacet이 면인지 정렬된 면 표를 한 번 훑어 확인합니다.** subfacet마다 이진 탐색하지 않습니다. 복원 단계는 subfacet을 한 번 정렬해 표와 맞춰 갑니다. 검증기는 이미 센 두 수를 비교하고, 둘이 다를 때만 예전처럼 탐색해 빠진 subfacet을 알려 줍니다. 결과와 메시지는 같습니다.
