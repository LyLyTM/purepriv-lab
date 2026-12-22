# purepriv-lab — Riêng tư thuần cho bài toán có cấu trúc: sketch trả giá theo chiều nội tại, lệch sketch trả giá mãi mãi

Mô phỏng chính xác (Fraction, thư viện chuẩn thuần) cơ chế mũ
(exponential mechanism) cho đầu ra có cấu trúc: phân hoạch hai phía của
đồ thị (MaxCut, khôi phục cộng đồng SBM) và chọn support thưa. Câu hỏi:
khi nào thu hẹp không gian đầu ra xuống một "sketch" chiều thấp giữ
nguyên epsilon riêng tư thuần mà vẫn tốt hơn — và khi nào nó phá hỏng
kết quả bất kể ngân sách riêng tư lớn đến đâu?

Lấy cảm hứng từ abstract arXiv:2612.34609 ("Pure Privacy for Structured
Problems in Polynomial Time", Chen, Sridharan & Steurer, nộp
21/12/2026). Chỉ đọc abstract nên đây là bản tái dựng tường minh, không
phải tái lập bài báo: abstract mô tả sketch-and-decode exponential
mechanism trên sketch tuyến tính thấp chiều với giải mã restricted
isometry, chi phí theo chiều nội tại thay vì chiều môi trường. Ở đây
"sketch" được thu nhỏ thành dạng kiểm toán được chính xác: chỉ cho phép
phân hoạch hằng trên r khối đỉnh (2^(r-1) ứng viên thay vì 2^(n-1)),
hoặc support là hợp của các bucket toạ độ nguyên. Điểm số là cỡ cut
(MaxCut) hoặc số cạnh nội bộ (cộng đồng, trên phân hoạch cân bằng) hoặc
số phiếu thu được (support thưa); độ nhạy dưới kề cạnh / một phiếu đổi
đúng bằng 1. Cơ chế P(y) ∝ α^score(y) với α hữu tỉ là riêng tư thuần
epsilon = 2 ln α, mọi xác suất/kỳ vọng đều là Fraction chính xác.

## Phát hiện chính (benchmark 8 bảng, ~16 giây)

- **Kiểm toán riêng tư chính xác: chặn epsilon không chặt, nhưng đúng.**
  Đồ thị n=8, quét mọi đồ thị kề cạnh: log-tỉ-số tối đa 0,128 / 0,252 /
  0,476 tại α = 5/4 / 3/2 / 2, chỉ bằng 73% / 57% / 40% của chặn
  epsilon = 2 ln α — hàm phân hoạch tự hấp thụ một phần. Thu hẹp ứng
  viên theo sketch (khối cố định, không phụ thuộc dữ liệu) giữ nguyên
  chặn này.
- **Cắt cụt top-K phá riêng tư thuần, delta đo được chính xác.** Giữ chỉ
  K phân hoạch điểm cao nhất làm support đổi giữa hai đồ thị kề:
  delta = 0,291 tại K=8, 0,119 tại K=16, 0,069 tại K=32, vẫn 0,085 tại
  K=64 và 0,003 tại K=127/128 — không đơn điệu theo K, và chỉ đúng 0
  khi K phủ toàn bộ support. "Gần như thuần" không phải thuần.
- **Nhầm mô hình kề là đắt:** cơ chế thiết kế cho kề cạnh (epsilon
  0,811 tại α=3/2) khi kiểm toán dưới kề đỉnh (một đỉnh đổi mọi cạnh)
  có log-tỉ-số tối đa 1,378, gấp 1,70 lần epsilon công bố (chặn lý
  thuyết tại Δ=n-1 là 5,677 nên vẫn còn dư, nhưng tuyên bố epsilon gốc
  đã sai).
- **Sketch khớp cấu trúc thắng áp đảo cùng epsilon; sketch lệch thua
  mãi mãi.** SBM n=12 (0,8/0,2), α=5/4 (epsilon 0,446): sketch khối
  khớp cộng đồng r=4 (3 ứng viên cân bằng) đạt lợi thế khôi phục
  0,856, r=6 (10 ứng viên) 0,663, trong khi toàn không gian cân bằng
  (462 ứng viên) chỉ 0,299 — ít ứng viên hơn nghĩa là ít nhiễu mũ hơn
  trên cùng epsilon. Nhưng sketch lệch r=6 (ghép mỗi đỉnh với đỉnh đối
  cộng đồng) cho lợi thế đúng 0 ở mọi α kể cả α=10, regret ~9,2–10,8
  không giảm theo ngân sách: sai số sketch là sàn bias, không phải
  nhiễu riêng tư. Lưu ý sketch khớp ở đây là oracle (khối chọn theo
  cộng đồng thật); sketch phải cố định không phụ thuộc dữ liệu hoặc
  được chọn riêng tư, nếu không chính sketch rò rỉ.
- **Khôi phục yếu SBM cần cả tín hiệu lẫn epsilon; mốc cơ hội ở n hữu
  hạn không phải 0.** Phân hoạch cân bằng ngẫu nhiên n=12 đã có lợi thế
  |tương quan| 0,2165. Tín hiệu yếu (0,55/0,45): α=4 (epsilon 2,77) chỉ
  nâng lên 0,286. Tín hiệu mạnh (0,9/0,1): α=3/2 cho 0,551, α=2 cho
  0,905, α=4 cho 0,997 — cùng epsilon, tín hiệu quyết định; khớp định
  tính abstract rằng khôi phục yếu thuần riêng tư khả thi trên ngưỡng
  Kesten–Stigum với mọi epsilon cố định, nhưng ở n=12 "mọi epsilon"
  vẫn cần tín hiệu đủ mạnh để thấy được.
- **MaxCut: regret cộng tính ~0,14–0,21·m ở các n đã thử.** n=10,
  epsilon 0,446/0,811/1,386 cho E[cut]/opt = 0,756/0,801/0,855 và
  P(tối ưu) = 0,038/0,069/0,143. Regret/m gần như không đổi theo n
  (6→12) tại α cố định: sai số cộng tính tỉ lệ với m chứ không tự
  biến mất khi đồ thị lớn lên ở epsilon cố định — dạng O(τ·m) của
  abstract cần α tăng theo 1/τ, không miễn phí.
- **Support thưa: không gian lớn hơn thắng nếu điểm số đúng, sketch
  bucket thua.** d=12, k=3, α=5/4: chọn đúng k-sparse (220 ứng viên)
  overlap 0,531; mọi tập con (4.096 ứng viên) với phạt cỡ 5 cho 0,775
  và phạt 0 cho 0,911 nhưng cỡ kỳ vọng 8,70 thay vì 3 — overlap cao
  một phần vì đoán thừa. Sketch bucket (4 ứng viên) chỉ 0,407 và bão
  hoà theo α: lại sàn bias.
- **Chia epsilon rồi "giữ bản tốt nhất" là rò rỉ chọn lựa.** Chia
  epsilon tổng (α=2) thành t lần phát hành: bản tốt nhất theo cut thật
  tăng 13,87 (t=1) → 14,90 (t=16), nhưng chọn bản tốt nhất dùng chính
  đồ thị riêng tư nên không phải hậu xử lý miễn phí; rút thật một bản
  giảm 13,87 → 11,40. Mức tăng biểu kiến là thông tin chưa trả tiền.
- **Chi phí liệt kê là lý do tồn tại của sketch:** ứng viên toàn không
  gian 2^(n-1) (n=30: 5,37×10^8) so sketch r=6 chỉ 32 ứng viên ở mọi
  n; liệt kê + chấm điểm chính xác n=14 mất 0,103 giây và tăng gấp đôi
  mỗi đỉnh.

Bắt/sửa trong lúc dựng: điểm cạnh nội bộ không ràng buộc bị phân hoạch
tầm thường (tất cả một phía) tối đa hoá, nên khôi phục cộng đồng bắt
buộc phân hoạch cân bằng; và bảng composition ban đầu trình bày
best-of-t như thắng lợi hợp lệ trước khi nhận ra chọn lựa oracle rò rỉ.

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 21 test
python3 -m benchmarks.bench                # 8 bảng, ~16 giây
```

## English summary

Exact (Fraction, stdlib-only) simulation of pure-DP exponential
mechanisms on structured outputs — graph bipartitions (MaxCut, balanced
SBM community recovery) and sparse support selection — inspired by the
abstract of arXiv:2612.34609. A data-independent block "sketch" keeps
the same epsilon while shrinking the candidate space: when aligned with
the planted structure it recovers far better at equal epsilon
(advantage 0.856 vs 0.299 at epsilon 0.446), and when misaligned its
advantage is exactly 0 at every budget (bias floor, not privacy noise).
Top-K truncation breaks pure DP with exactly computable delta
(0.291 at K=8, still 0.003 at K=127/128); node adjacency inflates the
true privacy loss to 1.70x the edge-adjacency epsilon; MaxCut additive
regret stays ~0.14-0.21 of m at fixed epsilon; and splitting epsilon
across releases only looks better if the best release is selected with
the private data itself.
