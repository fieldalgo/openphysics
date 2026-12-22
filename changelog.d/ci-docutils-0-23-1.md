# Security

## English

- CI tools: **docutils 0.23.1.** The Linux validation pins move docutils from 0.23 to 0.23.1, which closes two advisories (TeX injection in the LaTeX writer, unescaped image text in the HTML writers). docutils reaches CI only through twine's README check; the packages do not depend on it, and their READMEs are Markdown, which that check renders without docutils.

## 한국어

- CI 도구: **docutils 0.23.1.** Linux 검증용 고정 목록의 docutils를 0.23에서 0.23.1로 올려 보안 권고 두 건(LaTeX 출력기의 TeX 주입, HTML 출력기의 이스케이프되지 않은 이미지 문구)을 닫습니다. docutils는 twine의 README 검사를 통해서만 CI에 들어옵니다. 패키지는 docutils에 의존하지 않으며, README는 Markdown이라 이 검사도 docutils 없이 렌더링합니다.
