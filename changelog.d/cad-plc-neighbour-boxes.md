# Changed

## English

- `simcase`: **The CAD worker's meshing asks a body's neighbours only about the points inside their boxes.** To find which pieces of a body's faces lie in a contact, the worker asked every touching body about every piece, one point at a time; a package's substrate, with 258 neighbours, made about 68,000 such calls. It now asks each neighbour once, about the points inside its box. Every reply of the CAD tests and of the 64-, 144- and 256-bump packages' meshing replays is byte for byte the same as before.

## 한국어

- `simcase`: **CAD 작업기의 메시는 바디의 이웃에게 그 상자 안에 있는 점만 묻습니다.** 바디 면의 어느 조각이 접촉에 놓이는지 찾으려고, 작업기는 맞닿는 모든 바디에 모든 조각을 한 점씩 물었습니다. 이웃이 258개인 패키지의 기판은 그런 호출을 약 68,000번 했습니다. 이제 이웃마다 한 번, 그 상자 안에 있는 점들을 묻습니다. CAD 시험과 범프 64, 144, 256개 패키지의 메시 재생의 모든 응답은 이전과 바이트까지 같습니다.
