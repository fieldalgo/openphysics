# Fixed

## English

- `simcase` Studio: **the count before meshing is many times faster where a small mesh size lies on large faces.** On NIST CTC-03 with 0.93 mm on two faces of 80,900 mm² and two bores, in a mesh of 15.1 mm, it was stopped after more than 17 minutes; it now takes about 20 s. A small size on several faces of a large part in an air box can still take one to two minutes. The count measured the space around the part as well, and every triangle near each point again; it now leaves out what lies outside the bodies at once. Counts that finish are the same to the last bit. A count far past the element limit stops early, however small the size; it then says at least how many elements there are, as before, and no longer refuses such a size as "too fine to estimate".
- `simcase` Studio: **a run's 900 s limit also ends the count before meshing**, with `CAD_RUN_TIMEOUT`; it went on counting past it.

## 한국어

- `simcase` Studio: **넓은 면에 작은 메시 크기를 줄 때 메시 전 요소 수 세기가 몇 배에서 수십 배 빨라졌습니다.** 크기 15.1 mm인 NIST CTC-03의 80,900 mm² 면 둘과 구멍 둘에 0.93 mm를 주면 17분이 넘어도 끝나지 않아 멈춰야 했는데, 이제 약 20초 걸립니다. 공기 상자에 든 큰 부품의 여러 면에 작은 크기를 주면 아직 1~2분이 걸릴 수 있습니다. 전에는 부품 바깥의 공간까지 재고, 점마다 가까운 삼각형을 처음부터 다시 찾았습니다. 이제 바디 바깥은 바로 빼고 셉니다. 끝까지 센 수는 마지막 비트까지 같습니다. 요소 한도를 크게 넘는 경우는 크기가 아무리 작아도 일찍 멈추고, 전처럼 적어도 몇 개인지를 답하며, 그런 크기를 "너무 미세해 추정할 수 없다"고 거부하지 않습니다.
- `simcase` Studio: **실행의 900초 제한이 메시 전 요소 수 세기도 끝냅니다**(`CAD_RUN_TIMEOUT`). 전에는 제한을 넘어도 계속 셌습니다.
