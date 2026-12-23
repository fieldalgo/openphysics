# Changed

## English

- Studio CAD worker: **the meshing input of a package with more than about 400 bumps in an underfill takes less time.** The side of each contact is read from the other body's normal, and every such question copied the whole underfill. A body of 400 faces or more is now asked through the one face concerned. For 400 bumps the meshing input takes 25 s instead of 29 s on 4 CPUs, for 484 bumps 32 s instead of 36 s. The replies are byte-identical.

## 한국어

- Studio CAD 작업자: **언더필에 범프가 약 400개 넘게 든 패키지의 메시 입력이 더 빨리 만들어집니다.** 접촉마다 어느 쪽인지는 상대 바디의 법선으로 정하는데, 물을 때마다 언더필 전체가 복사됐습니다. 이제 면이 400개 이상인 바디에는 해당 면 하나만 두고 묻습니다. 범프 400개의 메시 입력은 CPU 4개에서 29 s 대신 25 s, 484개는 36 s 대신 32 s가 걸립니다. 응답은 바이트까지 같습니다.
