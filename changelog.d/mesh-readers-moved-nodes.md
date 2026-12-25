# Fixed

## English

- `simcase`: `read_abaqus` and `read_nastran` skipped cards that move nodes, and returned a wrong body without a word. They now refuse `*SYSTEM`, `*NMAP` and `*NODE` with a cylindrical or spherical `SYSTEM`, and `GRDSET` with a coordinate system. Tabs in fixed-width Nastran cards, which were misread, are refused.

## 한국어

- `simcase`: `read_abaqus`와 `read_nastran`이 절점을 옮기는 카드를 건너뛰어, 말없이 틀린 물체를 돌려주었습니다. 이제 `*SYSTEM`, `*NMAP`, 원통·구 좌표 `SYSTEM`을 준 `*NODE`, 좌표계를 준 `GRDSET`을 거부합니다. 고정 폭 Nastran 카드의 탭은 잘못 읽혔으므로 거부합니다.
