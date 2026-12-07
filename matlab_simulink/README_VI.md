# Mô hình Simulink tái lập kết quả bài EGYR-D-26-00675 (MATLAB R2024a)

## Cách chạy

1. Giải nén vào một thư mục, mở MATLAB R2024a, `cd` vào thư mục đó.
2. Tạo mô hình (chỉ cần một lần):

   ```matlab
   build_nnfpid_model        % tạo nnfpid_ackermann.slx
   ```

3. Chạy một kịch bản:

   ```matlab
   R = run_scenario('S4b', 'NNFPID');       % đường chữ S, mu = 0.4, bộ đề xuất
   R = run_scenario('S1',  'PID');
   R = run_scenario('S6',  'PID', 1, false); % S6 không chống bão hòa tích phân
   ```

   Kịch bản: `S1, S2, S3, S4a, S4b, S5a, S5b, S6`.
   Bộ điều khiển: `PID, FPID, NNFPIDg` (chỉ chỉnh hệ số), `NNFPID` (đề xuất), `SMC`, `MPC` (LTV-MPC lái + vòng tốc độ PID).

4. So sánh toàn bộ với kết quả Python trong bài:

   ```matlab
   run_all_compare            % ghi compare_simulink_python.csv
   ```

## Cấu trúc mô hình

| Khối | Nội dung |
|---|---|
| `Plant` (MATLAB Function) + `Integrator` | Xe 3 bậc tự do, lốp Pacejka theo mu, cơ cấu lái bậc nhất có giới hạn góc/tốc độ, trễ lực kéo, lực cản, gió ngang (`nnfpid_plant.m`) |
| `Controller` (MATLAB Function, Ts = 10 ms) | PID, Fuzzy–PID, NN–Fuzzy–PID, SMC, bù trước thích nghi, chống bão hòa (`nnfpid_controller.m`); LTV-MPC (`ltv_mpc_step.m`) |
| `Noise` (Random Number) | Nhiễu cảm biến chuẩn hóa, nhân với độ lệch chuẩn trong `Sc.sig` |
| `ZOH_t`, `ZOH_x` | Giữ bậc không 10 ms cho thời gian và trạng thái |
| `log_x`, `log_u`, `log_dbg` | Ghi trạng thái, lệnh điều khiển, sai số và hệ số |

Bộ giải: ode4 (RK4) bước cố định 2 ms, giống bản Python. Dữ liệu đường, tham số, hệ số đã chỉnh và trọng số khởi tạo của mạng nằm trong `nnfpid_data.mat`.

## Đã kiểm chứng gì

- `nnfpid_controller.m`, `ltv_mpc_step.m` và `nnfpid_plant.m` đã được chạy (bằng GNU Octave, vòng lặp RK4 trong `verify_port_no_simulink.m`) với chính chuỗi nhiễu của Python, seed 1. Sai số ngang lớn nhất trùng với Python đến 6 chữ số; RMSE lệch dưới 0,03% (do khác một mẫu ở mốc t = 1 s):

  | Kịch bản | Bộ | Python RMSE (m) | Bản MATLAB RMSE (m) |
  |---|---|---|---|
  | S1 | PID | 0.013610 | 0.0136 |
  | S1 | NNFPID | 0.011514 | 0.0115 |
  | S4b | PID | 0.110185 | 0.110205 |
  | S4b | FPID | 0.116396 | 0.116417 |
  | S4b | NNFPIDg | 0.112385 | 0.112406 |
  | S4b | NNFPID | 0.078466 | 0.078480 |
  | S4b | SMC | 0.231711 | 0.231754 |
  | S5b | SMC | 0.014199 | 0.014205 |
  | S5b | NNFPID | 0.018455 | 0.018459 |
  | S1 | MPC | 0.022288 | 0.022291 |
  | S4b | MPC | 0.127571 | 0.127582 |
  | S5a | MPC | 0.004267 | 0.004269 |
  | S5b | MPC | 0.029152 | 0.029156 |

  Có thể tự kiểm tra lại: `verify_port_no_simulink('S4b','NNFPID',1,'py_noise_seed1.mat')`.

- **Chưa kiểm chứng:** file `.slx` và script `build_nnfpid_model.m` chưa được chạy trên Simulink (môi trường soạn không có MATLAB/Simulink). Nếu R2024a báo lỗi khi dựng mô hình, gửi lại thông báo lỗi để sửa.

## Lưu ý

- Trong Simulink, nhiễu cảm biến sinh bằng khối Random Number nên từng lần chạy khác bản Python một chút. Hãy so với trung bình 5 seed (`python_reference_mean5seeds.csv`); trong Python, độ phân tán giữa các seed dưới khoảng 3%.
- LTV-MPC: Python giải QP bằng OSQP (sai số 1e-4); bản MATLAB dùng bài toán QP rút gọn 20 biến và thuật toán ADMM kiểu OSQP tự viết, sai số chặt hơn, nên không cần Optimization Toolbox hay MPC Toolbox. Kết quả khớp Python dưới 0,05% (bảng trên). Trong Octave, toàn bộ kịch bản S1 với MPC chạy hết khoảng 20 s; trong Simulink nên chạy ở chế độ Accelerator nếu thấy chậm (`set_param('nnfpid_ackermann','SimulationMode','accelerator')`).
- Tham số của các khối đọc từ biến workspace `Pn, Pt, Gc, Sc, Sp, SIM` do `setup_scenario.m` tạo; `run_scenario.m` tự gán các biến này.
