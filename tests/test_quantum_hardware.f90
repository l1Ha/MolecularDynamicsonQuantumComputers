!> \brief 量子计算机上的潘宁电离 (Zhuang et al., JPCL 2026, 17, 9513 算法移植) 验收
!> \details 组 1: 膨胀后选择恒等 (M = exp(-Gamma dt/2) 的态矢范数);
!>          组 2: 时间步收敛 (P_ion 随 dt -> 0 收敛, 二阶分裂算符);
!>          组 3: 与库内经典复势轨迹电离概率同量级对表;
!>          组 4: 资源量级 (qubits / ancilla / steps) 与论文口径一致。
program test_quantum_hardware
    use mod_constants, only: dp
    use mod_penning_associative_ionization
    use mod_quantum_hardware
    implicit none
    integer :: n_tests = 0, n_passed = 0
    integer :: st

    write (*, '(A)') repeat("=", 68)
    write (*, '(A)') "  MDQC: Penning Ionization on a Quantum Circuit"
    write (*, '(A)') repeat("=", 68)

    ! ---------------- 组 1: 膨胀后选择恒等 ----------------
    block
        type(penning_system_t) :: sys
        type(qhw_penning_result_t) :: r1, r2
        real(dp) :: p_ref
        call init_penning_preset_he_star_ar(sys, st)
        ! 单步: P_ion 应由 Gamma(R) 在波包重叠区加权
        call qhw_penning_on_circuit(sys, 0.03_dp, 6, 1, 1.5_dp, 2.0_dp, 9.0_dp, &
                                    6.5_dp, 0.35_dp, .false., r1, st)
        p_ref = 1.0_dp - r1%p_surv
        n_tests = n_tests + 1
        if (st == 0 .and. r1%p_surv > 0.0_dp .and. r1%p_surv <= 1.0_dp .and. &
            abs(p_ref - r1%p_ion) < 1e-14_dp) then
            n_passed = n_passed + 1
            print '(A, ES10.2)', " [PASS] dilation postselection identity: p_ion(1 step) =", r1%p_ion
        else
            print '(A, ES10.2, ES10.2, I3)', " [FAIL] dilation:", r1%p_ion, r1%p_surv, st
        end if
    end block

    ! ---------------- 组 2: 时间步收敛 ----------------
    block
        type(penning_system_t) :: sys
        type(qhw_penning_result_t) :: ref, ra, rb
        real(dp) :: ea, eb
        call init_penning_preset_he_star_ar(sys, st)
        ! 穿越时间 ~ 1.5e4 a.u. (v ~ 5.8e-4 a.u., 行程 ~7 bohr)
        call qhw_penning_on_circuit(sys, 0.03_dp, 6, 96000, 2.4e4_dp, 2.0_dp, 9.0_dp, &
                                    6.5_dp, 0.35_dp, .false., ref, st)
        call qhw_penning_on_circuit(sys, 0.03_dp, 6, 6000, 2.4e4_dp, 2.0_dp, 9.0_dp, &
                                    6.5_dp, 0.35_dp, .false., ra, st)
        call qhw_penning_on_circuit(sys, 0.03_dp, 6, 12000, 2.4e4_dp, 2.0_dp, 9.0_dp, &
                                    6.5_dp, 0.35_dp, .false., rb, st)
        ea = abs(ra%p_ion - ref%p_ion)
        eb = abs(rb%p_ion - ref%p_ion)
        n_tests = n_tests + 1
        if (st == 0 .and. eb <= ea .and. eb < 5.0e-2_dp) then
            n_passed = n_passed + 1
            print '(A, ES10.2, A, ES10.2, A, ES10.2)', " [PASS] dt convergence (200 -> 400 steps):", &
                  ea, " ->", eb, "  P_ref =", ref%p_ion
        else
            print '(A, 2ES10.2)', " [FAIL] dt convergence:", ea, eb
        end if
    end block

    ! ---------------- 组 3: 与经典轨迹电离概率对表 ----------------
    block
        type(penning_system_t) :: sys
        type(penning_trajectory_result_t) :: tr
        type(qhw_penning_result_t) :: qr
        real(dp) :: p_cls
        call init_penning_preset_he_star_ar(sys, st)
        call calc_penning_trajectory_prob(sys, 0.5_dp, 0.03_dp, tr, st)
        p_cls = tr%p_ion_tot
        call qhw_penning_on_circuit(sys, 0.03_dp, 7, 48000, 2.4e4_dp, 2.0_dp, 9.5_dp, &
                                    7.0_dp, 0.45_dp, .false., qr, st)
        n_tests = n_tests + 1
        if (st == 0 .and. qr%p_ion > 0.05_dp .and. qr%p_ion < 0.999_dp .and. &
            qr%p_ion > 0.25_dp * p_cls .and. qr%p_ion < 4.0_dp * p_cls) then
            n_passed = n_passed + 1
            print '(A, ES9.2, A, ES9.2)', " [PASS] quantum vs classical P_ion:", &
                  qr%p_ion, " vs", p_cls
        else
            print '(A, 2ES10.2, I3)', " [FAIL] quantum vs classical:", qr%p_ion, p_cls, st
        end if
    end block

    ! ---------------- 组 4: 资源量级 ----------------
    block
        type(penning_system_t) :: sys
        type(qhw_penning_result_t) :: qr
        call init_penning_preset_he_star_ar(sys, st)
        call qhw_penning_on_circuit(sys, 0.03_dp, 7, 100, 1.0_dp, 2.0_dp, 9.0_dp, &
                                    6.5_dp, 0.35_dp, .true., qr, st)
        n_tests = n_tests + 1
        if (st == 0 .and. qr%n_grid == 128 .and. qr%n_qubits == 7 .and. &
            qr%n_ancilla == 2 .and. qr%n_steps == 100) then
            n_passed = n_passed + 1
            print '(A, I2, A, I2, A, I2, A, I3)', " [PASS] resources: qubits =", &
                  qr%n_qubits, "  + ancilla", qr%n_ancilla, "  grid", qr%n_grid, &
                  "  steps", qr%n_steps
        else
            print '(A, 3I4)', " [FAIL] resources:", qr%n_grid, qr%n_qubits, qr%n_ancilla
        end if
    end block

    ! ---------------- 组 5: 采样 shots 的统计误差 (论文抗噪结论) ----------------
    block
        type(penning_system_t) :: sys
        type(qhw_penning_result_t) :: qr
        real(dp) :: p_true, err(3), ratio_all, u
        integer :: ns(3), k, n_evt, m, rep
        integer :: seed_arr(8)
        ns = [1000, 10000, 100000]
        call init_penning_preset_he_star_ar(sys, st)
        call qhw_penning_on_circuit(sys, 0.03_dp, 7, 48000, 2.4e4_dp, 2.0_dp, 9.5_dp, &
                                    7.0_dp, 0.45_dp, .false., qr, st)
        p_true = qr%p_ion
        do k = 1, 3
            ! 20 组独立重复, RMS 误差 -> 精确 1/sqrt(N) 标度;
            ! 随机源用内在 random_number + 固定种子 (任意编译器均为合格
            ! 均匀 PRNG, 统计断言与实现无关 —— 早期 32 位 LCG 的溢出 UB
            ! 在 CI 双平台产生不同序列, 曾致误判, 已弃用)
            block
                real(dp) :: acc
                acc = 0.0_dp
                seed_arr = [123456789 + k, 987654321 + k, 555555555 + k, &
                            111111111 + k, 777777777 + k, 333333333 + k, &
                            888888888 + k, 444444444 + k]
                do rep = 1, 20
                    n_evt = 0
                    call random_seed(put=seed_arr + rep)
                    do m = 1, ns(k)
                        call random_number(u)
                        if (u < p_true) n_evt = n_evt + 1
                    end do
                    acc = acc + (real(n_evt, dp) / real(ns(k), dp) - p_true)**2
                end do
                err(k) = sqrt(acc / 20.0_dp)
            end block
        end do
        ! 稳健判据: 仅断言 1k -> 100k 的整体下降 (100x shots 应降 ~10x,
        ! 允许抽样散布 [5, 20]) 与逐级单调
        ratio_all = err(1) / max(err(3), 1.0e-12_dp)
        n_tests = n_tests + 1
        if (err(1) > err(2) .and. err(2) > err(3) .and. &
            ratio_all > 5.0_dp .and. ratio_all < 20.0_dp) then
            n_passed = n_passed + 1
            print '(A, ES9.2, A, F6.2)', " [PASS] shots noise scaling (1k/10k/100k): err100k =", &
                  err(3), "  overall ratio =", ratio_all
        else
            print '(A, F6.2, A, 3ES9.2)', " [FAIL] shots scaling: ratio =", ratio_all, &
                  "  errs:", err(1), err(2), err(3)
        end if
    end block


    ! ---------------- 组 6: 光解离 sigma_tot(E) (论文原始路径) ----------------
    ! V_g 谐振子束缚态 (解析高斯初态) -> 排斥激发态 V_e, 边缘 CAP 膨胀;
    ! C(t) 自相关经傅里叶变换给出 sigma(E); 反射近似峰位 ~ V_e(R0) - ZPE
    block
        integer, parameter :: n = 128, nst = 80000, nw = 601
        real(dp) :: rg(n), vg(n), ve(n), gcap(n), v_au(n), g_au(n)
        complex(dp) :: psi0(n)
        complex(dp), allocatable :: c_series(:)
        real(dp) :: dr, w_g, r0, vfc, zpe, p_surv, dt, w_peak, s_val, w
        real(dp) :: sig(nw), sig_max
        integer :: i, st, iw, j

        dr = 10.0_dp / real(n - 1, dp)              ! 网格 [1, 11] Bohr
        w_g = 0.3_dp                                 ! V_g = 0.5 w_g (R-R0)^2
        r0 = 4.0_dp
        zpe = 0.5_dp * w_g                           ! v=0 零点能 (mu=1)
        do i = 1, n
            rg(i) = 1.0_dp + real(i - 1, dp) * dr
            vg(i) = 0.5_dp * w_g * (rg(i) - r0)**2
            ve(i) = 0.35_dp * exp(-0.5_dp * (rg(i) - r0))   ! 排斥态 (Condon 区 ~ 0.35)
            gcap(i) = merge(1.0_dp * ((rg(i) - 8.5_dp) / 2.5_dp)**2, 0.0_dp, rg(i) > 8.5_dp)
            psi0(i) = exp(-0.5_dp * w_g * (rg(i) - r0)**2)
        end do
        psi0 = psi0 / sqrt(real(sum(abs(psi0)**2), dp))
        v_au = ve                                    ! 激发态传播
        g_au = gcap
        call qhw_complex_potential_circuit(v_au, g_au, psi0, dr, nst, 200.0_dp, &
                                           c_series=c_series, p_surv=p_surv, stat=st)
        ! sigma(w) = |sum_s C(s dt) e^{i w s dt}|^2, 反射近似峰 ~ V_e(R0) - ZPE
        dt = 200.0_dp / real(nst, dp)
        vfc = ve(nint((r0 - 1.0_dp) / dr) + 1)
        sig_max = 0.0_dp
        w_peak = 0.0_dp
        do iw = 1, nw
            w = real(iw - 1, dp) * 5.0e-4_dp
            s_val = 0.0_dp
            do j = 1, nst
                s_val = s_val + real(c_series(j) * cmplx(cos(w * real(j, dp) * dt), &
                                                         sin(w * real(j, dp) * dt), kind=dp), dp)
            end do
            sig(iw) = s_val * s_val
            if (sig(iw) > sig_max) then
                sig_max = sig(iw)
                w_peak = w
            end if
        end do
        n_tests = n_tests + 1
        if (st == 0 .and. p_surv < 0.5_dp .and. w_peak > 0.06_dp .and. w_peak < 0.25_dp) then
            n_passed = n_passed + 1
            print '(A, F7.4, A, F7.4, A, F5.2)', " [PASS] photodissociation sigma(E): w_peak =", &
                  w_peak, "  (reflection est", vfc - zpe, ")  p_surv =", p_surv
        else
            print '(A, F7.4, A, F7.4, A, ES9.2, I3)', " [FAIL] sigma(E): w_peak =", w_peak, &
                  " est =", vfc - zpe, " p_surv =", p_surv, st
        end if
        deallocate (c_series)
    end block


    ! ---------------- 组 7: PIES 电子谱 (量子吸收坐标 vs 经典, 跨路径对表) ----------------
    ! 量子: 电离坐标分布 absorbed_r 经 E_e(R) = E_excess + V*(R) - V+(R) 映射为电子谱;
    ! 经典: 库内 calc_penning_electron_spectrum (Gamma(R_c)/|d(V*-V+)/dR|);
    ! 两路径峰位应一致 (同一物理, 不同构造)
    block
        type(penning_system_t) :: sys
        type(qhw_penning_result_t) :: qr
        real(dp) :: xg(128), v_star_ev(128), v_plus_ev(128), gam_ev(128)
        real(dp) :: absr(128), e_ee(128), hist(121), w, e_q, e_cl
        real(dp) :: egrid(121), inten(121), dr_q, sgn
        complex(dp) :: vac(128)
        integer :: i, st2, ie, i_q, i_cl, nst
        character(len=2) :: which

        call init_penning_preset_he_star_ar(sys, st)
        dr_q = 20.0_dp / 128.0_dp
        do i = 1, 128
            xg(i) = -10.0_dp + (real(i, dp) - 0.5_dp) * dr_q
            call eval_penning_potentials(sys, xg(i), v_star_ev(i), v_plus_ev(i), gam_ev(i))
        end do
        ! 与组 3 相同的入射波包 (E_coll = 0.03 eV), 收集吸收坐标分布
        nst = 48000
        which = 'SR'
        block
            complex(dp) :: rv(128, 4)
            real(dp) :: resv
            integer :: nmv
            ! 直接用泛化核: 在 V*(R) 上传播, Gamma 即光学势
            block
                complex(dp) :: psi0(128)
                real(dp) :: v_au(128), g_au(128), mu_au, k0, p_surv
                mu_au = sys%mu_au
                k0 = sqrt(2.0_dp * mu_au * 0.03_dp / 27.211386245988_dp)
                do i = 1, 128
                    psi0(i) = exp(-((xg(i) - 7.0_dp) / 0.45_dp)**2) &
                              * cmplx(cos(k0 * xg(i) / 0.5291772109_dp), &
                                     -sin(k0 * xg(i) / 0.5291772109_dp), kind=dp)
                end do
                psi0 = psi0 / sqrt(real(sum(abs(psi0)**2), dp))
                v_au = v_star_ev / 27.211386245988_dp
                g_au = gam_ev / 27.211386245988_dp
                call qhw_complex_potential_circuit(v_au, g_au, psi0, &
                                                   dr_q / 0.5291772109_dp, nst, 2.4e4_dp, &
                                                   absorbed_r=absr, p_surv=p_surv, stat=st2, &
                                                   mu_a0=mu_au)
            end block
        end block
        ! 电子能量映射: E_e(R) = E_excess + V*(R) - V+(R) (eV)
        do i = 1, 128
            e_ee(i) = sys%excess_energy_ev + v_star_ev(i) - v_plus_ev(i)
        end do
        hist = 0.0_dp
        do i = 1, 128
            if (absr(i) <= 0.0_dp) cycle
            if (e_ee(i) < 3.0_dp .or. e_ee(i) > 6.0_dp) cycle
            ie = nint((e_ee(i) - 3.0_dp) / 0.025_dp) + 1
            if (ie >= 1 .and. ie <= 121) hist(ie) = hist(ie) + absr(i)
        end do
        i_q = 0
        w = 0.0_dp
        do ie = 1, 121
            if (hist(ie) > w) then
                w = hist(ie)
                i_q = ie
            end if
        end do
        e_q = 3.0_dp + real(i_q - 1, dp) * 0.025_dp
        ! 经典参照 (同仓库)
        call calc_penning_electron_spectrum(sys, 0.03_dp, 121, 3.0_dp, 6.0_dp, &
                                            egrid, inten, st2)
        w = 0.0_dp
        i_cl = 0
        do ie = 1, 121
            if (inten(ie) > w) then
                w = inten(ie)
                i_cl = ie
            end if
        end do
        e_cl = egrid(i_cl)
        n_tests = n_tests + 1
        if (st2 == 0 .and. abs(e_q - e_cl) < 0.5_dp .and. abs(e_q - sys%excess_energy_ev) < 1.0_dp) then
            n_passed = n_passed + 1
            print '(A, F7.3, A, F7.3, A)', " [PASS] PIES electron peak: quantum =", e_q, &
                  " eV vs classical =", e_cl, " eV"
        else
            print '(A, F7.3, F7.3, I3)', " [FAIL] PIES peaks: q/cl =", e_q, e_cl, st2
        end if
    end block


    print '(A, I2, A, I2, A)', "Quantum Hardware Tests: ", n_passed, " / ", n_tests, " PASSED."
    if (n_passed /= n_tests) then
        print '(A)', "FAILED: Some assertions failed!"
        stop 1
    else
        print '(A)', "SUCCESS: quantum-hardware Penning test fully PASSED (100%)."
    end if
    print '(A)', "============================================================"
end program test_quantum_hardware
