# Changed

## English

- Studio: **a file that cannot be added is no longer called a STEP file.** A file that is not UTF-8 text with only CR, LF and TAB as control characters, or that would take a model's files past 10 MiB, is refused with "This file cannot be added", since the rule holds for STEP and IGES files alike. A file that is neither format quotes the beginning of its first line. An assembly file over the limits (64 instances, 32 part definitions) gives both counts and both limits and suggests importing the solids needed into one part.

## 한국어

- Studio: **더할 수 없는 파일을 STEP 파일이라고 부르지 않습니다.** 제어 문자가 CR, LF, TAB뿐인 UTF-8 텍스트가 아니거나 모델의 파일 합계를 10 MiB 넘게 만드는 파일은 "이 파일을 더할 수 없습니다"로 거절합니다. 이 규칙은 STEP과 IGES 파일 모두에 맞기 때문입니다. 어느 형식도 아닌 파일은 첫 줄의 시작을 인용합니다. 한도(인스턴스 64개, 부품 정의 32개)를 넘는 조립 파일은 두 수와 두 한도를 알리고, 필요한 솔리드만 골라 한 부품으로 가져오라고 권합니다.
