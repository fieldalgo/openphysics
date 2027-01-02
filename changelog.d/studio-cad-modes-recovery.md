# Fixed

## English

- `simcase` Studio CAD: **a browser recovery save that holds a natural-frequency run no longer stops.** When the 3D model does not fit the 16 MiB recovery limit with its maps, Studio writes the runs that do not fit without their maps; a `cad-modes-v1` run (CAD document v17, section 4) threw "Not a thermal-steady3d-run-v1 record with its map." instead, so nothing was kept. It is now kept with its frequencies, masses and warnings, and its mode shapes come back when the run is recomputed, as for the other CAD runs. The other CAD record kinds were checked in the same place and were already written this way.

## 한국어

- `simcase` Studio CAD: **고유 진동수 실행이 들어 있는 브라우저 복구 저장이 더는 멈추지 않습니다.** 3D 모델이 맵과 함께 16 MiB 복구 한도에 들어가지 않으면 Studio는 들어가지 않는 실행을 맵 없이 씁니다. 그런데 `cad-modes-v1` 실행(CAD 문서 v17의 4절)은 "Not a thermal-steady3d-run-v1 record with its map."를 던져 아무것도 남지 않았습니다. 이제 진동수, 질량, 경고와 함께 남고, 모드 모양은 다른 CAD 실행처럼 실행을 다시 계산하면 돌아옵니다. 같은 곳에서 다른 CAD 기록 종류도 확인했으며, 이미 이렇게 쓰이고 있었습니다.
