# Changed

## English

- Studio: **every CAD worker request may now take 60 s plus 3 s per MiB of file text**: listing a file's solids, opening or rebuilding a model, writing a STEP file and preparing the faces for meshing. Before, the limit was 20 s, and 30 s for preparing a mesh. A large file that the kernel refuses is now refused with its reason, where it used to end in a timeout, and removing small features may search for as long. A request that hangs is reported 30 to 40 s later than before; **Stop** still ends it at once.

## 한국어

- Studio: **모든 CAD 작업기 요청이 이제 60 s에 파일 텍스트 MiB당 3 s까지 걸릴 수 있습니다.** 파일의 솔리드 목록, 모델 열기와 다시 만들기, STEP 파일 쓰기, 메시를 위한 면 준비가 해당합니다. 전에는 20 s였고 메시 준비는 30 s였습니다. 커널이 거부하는 큰 파일은 이제 시간 초과로 끝나지 않고 이유와 함께 거부되며, 작은 형상 제거도 그만큼 오래 찾을 수 있습니다. 정말 멈춘 요청은 전보다 30~40 s 늦게 알려집니다. **멈추기**는 여전히 바로 끝냅니다.
