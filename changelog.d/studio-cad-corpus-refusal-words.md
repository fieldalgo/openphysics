# Changed

## English

- Studio: **three CAD refusals seen on public STEP files now say what you can do.**
  - A file with no solid says it may hold only surfaces, wires, triangle meshes or annotations, and asks for the part to be exported as a B-rep solid.
  - A solid that fails the validity check says the import's repair only closes gaps up to 0.001 mm, and suggests exporting it again with a tighter tolerance or as a single solid.
  - A CAD worker timeout gives the time limit, 20 s plus 3 s per MiB of file text. While meshing, the message says the worker was preparing the faces for meshing (30 s plus 3 s per MiB), that a larger mesh size does not always help, and that a simpler export with fewer faces does.
  - The other refusals these files give (mesher, flat tetrahedra, faces that cannot be sampled, the element limit) already named a size or tolerance to change and are unchanged.

## 한국어

- Studio: **공개 STEP 파일에서 나온 CAD 거절 세 가지가 할 수 있는 일을 알립니다.**
  - 솔리드가 없는 파일은 곡면, 선, 삼각형 메시나 주석만 담고 있을 수 있다고 하고, 부품을 B-rep 솔리드로 내보내라고 합니다.
  - 유효성 검사를 통과하지 못한 솔리드는 가져오기 복구가 0.001 mm까지의 틈만 고친다고 하고, 더 엄격한 허용오차나 솔리드 하나로 다시 내보내라고 권합니다.
  - CAD 작업기 시간 초과는 한도(20 s에 파일 텍스트 MiB당 3 s)를 알립니다. 메시 생성 중이면 면을 메시용으로 준비하던 중(30 s에 MiB당 3 s)이었다고 하고, 메시 크기를 키워도 늘 도움이 되지는 않으며 면이 더 적은 단순한 부품으로 내보내라고 합니다.
  - 이 파일들이 내는 다른 거절(메시 생성기, 납작한 사면체, 나눌 수 없는 면, 요소 한도)은 이미 바꿀 크기나 허용오차를 알려 그대로입니다.
