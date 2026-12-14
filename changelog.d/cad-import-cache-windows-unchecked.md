# Changed

## English

- `simcase` Studio: **the docs say that the CAD import cache's owner and write check is not made on Windows.** The server refuses a cache directory that another user owns or that others can write by reading the POSIX owner and mode bits; Windows has neither, and ACLs are not inspected, so there the directory is used whoever owns it or can write it. The behavior is unchanged; the test now asserts it per OS. [CAD document version 7](docs/packages/simcase/cad_document_v7.md#10-worker-protocol-6-and-the-studio-routes).

## 한국어

- `simcase` Studio: **CAD 가져오기 캐시의 소유자·쓰기 확인을 Windows에서는 하지 않는다고 문서에 적습니다.** 서버는 POSIX 소유자와 모드 비트를 읽어 다른 사용자가 소유하거나 다른 사람이 쓸 수 있는 캐시 디렉터리를 쓰지 않습니다. Windows에는 둘 다 없고 ACL은 보지 않으므로, Windows에서는 누가 소유하거나 쓸 수 있든 그 디렉터리를 씁니다. 동작은 그대로이고, 테스트가 이제 OS마다 그 동작을 단언합니다. [CAD 문서 버전 7](packages/simcase/cad_document_v7.md#10-작업기-프로토콜-6과-studio-경로).
