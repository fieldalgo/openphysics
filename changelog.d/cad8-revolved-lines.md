# Added

## English

- `simcase`: **a CAD import can read revolved lines as the cylinders, cones and planes they are.** IGES files, and some STEP files, write these faces as a line turned about an axis, which the kernel held as splines: they were refused more often and meshed more slowly, and flat ends written so were refused as open. With `"surfaces": "analytic"` on an `import` (document version 16) each such face is read as its exact surface. A line that is not exactly one of the three is left as written, and a solid refused that way is read again as written. The reply says which reading was used, and the listing names the faces (`converted_faces`). Imports without the key are read as before.

## 한국어

- `simcase`: **CAD 가져오기가 회전한 직선을 원래의 원기둥, 원뿔, 평면으로 읽을 수 있습니다.** IGES 파일과 일부 STEP 파일은 이런 면을 축 둘레로 돌린 직선으로 씁니다. 커널은 이를 스플라인으로 다뤄 더 자주 거부하고 더 느리게 메시했으며, 이렇게 쓴 평평한 끝면은 닫히지 않는다고 거부했습니다. `import`에 `"surfaces": "analytic"`을 두면(문서 버전 16) 그런 면을 정확한 곡면으로 읽습니다. 셋 중 어느 것도 정확히 아닌 직선은 적힌 대로 두고, 그렇게 읽어 거부되는 솔리드는 적힌 대로 다시 읽습니다. 응답은 어느 쪽으로 읽었는지 알리고, 목록은 해당 면을 보여 줍니다(`converted_faces`). 이 키가 없는 가져오기는 이전과 같이 읽습니다.
