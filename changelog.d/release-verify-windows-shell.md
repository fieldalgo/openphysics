# Fixed

## English

- The Release workflow's check after the upload runs on Windows. Its step read the
  version in PowerShell, where `"$VERSION"` is empty, so the two Windows rows of the
  0.0.2 release asked pip for `openphysics==` and failed. The published files are not
  affected.

## 한국어

- 릴리스 워크플로가 업로드 뒤에 하는 검사가 Windows에서도 돕니다. 그 단계는 버전을
  PowerShell에서 읽었는데, 거기서는 `"$VERSION"`이 빈 값이라 0.0.2 릴리스의 Windows 두
  곳이 pip에 `openphysics==`를 요청하고 실패했습니다. 올라간 파일에는 영향이 없습니다.
