# Changed

## English

- Tests: **the thermal output-target tests check the same properties on Windows.** A dangling link left in place was compared with the text it was created from, but Windows reads an absolute link target back with a `\\?\` prefix: the tests now compare the link's text after the refused save with its text before. The constructor-failure test injected its failure into `os.open`, which pins the output directory on POSIX only (Windows pins it with `CreateFileW`); it now injects into the directory pin both take. The product code is unchanged; 7 Windows Server 2022 failures had these causes.

## 한국어

- 테스트: **열 출력 대상 테스트가 Windows에서도 같은 성질을 확인합니다.** 그대로 남은 끊어진 링크를 만들 때의 텍스트와 비교했는데, Windows는 절대 링크 대상을 `\\?\` 접두사와 함께 읽습니다. 이제 거부된 저장 뒤의 링크 텍스트를 저장 전 텍스트와 비교합니다. 생성자 실패 테스트는 실패를 `os.open`에 넣었는데, 출력 디렉터리를 `os.open`으로 고정하는 것은 POSIX뿐입니다(Windows는 `CreateFileW`). 이제 두 OS가 모두 지나는 디렉터리 고정에 실패를 넣습니다. 제품 코드는 그대로이며, Windows Server 2022 실패 7개의 원인이 이것이었습니다.
