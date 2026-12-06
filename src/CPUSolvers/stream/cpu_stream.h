namespace stream_cpu
{
    double dx1(unsigned int l, double* arr) {
        return (arr[l + 1] - arr[l - 1]) / (2.0 * host.grid.hx);
    };

    double dy1(unsigned int l, double* arr) {
        return (arr[l + host.grid.offset] - arr[l - host.grid.offset]) / (2.0 * host.grid.hy);
    };

    double dx2(unsigned int l, double* arr) {
        return (arr[l + 1] - 2.0 * arr[l] + arr[l - 1]) / (host.grid.hx * host.grid.hx);
    };

    double dy2(unsigned int l, double* arr) {
        return (arr[l + host.grid.offset] - 2.0 * arr[l] + arr[l - host.grid.offset]) / (host.grid.hy * host.grid.hy);
    };

    double dx1_eq_0_forward(unsigned int l, double* f) {
        return (4.0 * f[l + 1] - f[l + 2]) / 3.0;
    }
    double dx1_eq_0_back(unsigned int l, double* f) {
        return (4.0 * f[l - 1] - f[l - 2]) / 3.0;
    }
    double dy1_eq_0_up(unsigned int l, double* f) {
        return (4.0 * f[l + host.grid.offset] - f[l + 2 * host.grid.offset]) / 3.0;
    }
    double dy1_eq_0_down(unsigned int l, double* f) {
        return (4.0 * f[l - host.grid.offset] - f[l - 2 * host.grid.offset]) / 3.0;
    }

    double dx1_forward(unsigned int l, double *f) {
        return -0.5 * (3.0 * f[l] - 4.0 * f[l + 1] + f[l + 2]) / host.grid.hx;
    }
    double dx1_back(unsigned int l, double *f) {
        return  0.5 * (3.0 * f[l] - 4.0 * f[l - 1] + f[l - 2]) / host.grid.hx;
    }
    double dy1_up(unsigned int l, double *f) {
        return  -0.5 * (3.0 * f[l] - 4.0 * f[l + host.grid.offset] + f[l + 2 * host.grid.offset]) / host.grid.hy;
    }
    double dy1_down(unsigned int l, double *f) {
        return  0.5 * (3.0 * f[l] - 4.0 * f[l - host.grid.offset] + f[l - 2 * host.grid.offset]) / host.grid.hy;
    }


    #define VX_ dy1(l, ksi)
    #define VY_ -dx1(l, ksi)

    void vorticity(double* omega_new, double* omega, double* ksi, double* T, double* C)
    {
        auto InnerComputing = [&](unsigned int l) {
            return omega[l] + host.tau * (
                (dx1(l, ksi) * dy1(l, omega) - dy1(l, ksi) * dx1(l, omega)) //nonlinear term
                + (dx2(l, omega) + dy2(l, omega)) /** host.physics.Pr*/

                + host.physics.grav_y * host.physics.Ra / host.physics.Pr * (dx1(l, T) - host.physics.density_x)
                - host.physics.grav_x * host.physics.Ra / host.physics.Pr * (dy1(l, T) - host.physics.density_y)

                + host.physics.grav_y * host.physics.Rad / (host.physics.Pr * host.physics.Le) * (dx1(l, C) - host.physics.density_x)
                - host.physics.grav_x * host.physics.Rad / (host.physics.Pr * host.physics.Le) * (dy1(l, C) - host.physics.density_y)
                );
        };

        for (unsigned int j = 0; j <= host.grid.ny; ++j) {
            for (unsigned int i = 0; i <= host.grid.nx; ++i) {
                unsigned int l = i + host.grid.offset * j;

                if (l < host.grid.N) {
                    /* INNER */
                    if (i > 0 && i < host.grid.nx && j > 0 && j < host.grid.ny) {
                        omega_new[l] = InnerComputing(l);
                    }
                    else {
                        if (j == 0 && (i > 0 && i < host.grid.nx)) {
                            omega_new[l] = -0.5 / (host.grid.hy * host.grid.hy) * (8.0 * ksi[l + host.grid.offset] - ksi[l + host.grid.offset * 2]);
                            continue;
                        }
                        else if (j == host.grid.ny && (i > 0 && i < host.grid.nx)) {
                            omega_new[l] = -0.5 / (host.grid.hy * host.grid.hy) * (8.0 * ksi[l - host.grid.offset] - ksi[l - host.grid.offset * 2]);
                            continue;
                        }

                        if (host.xbc == 0) { // closed
                            if (i == 0 && (j > 0 && j < host.grid.ny))
                                omega_new[l] = -0.5 / (host.grid.hx * host.grid.hx) * (8.0 * ksi[l + 1] - ksi[l + 2]);
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny))
                                omega_new[l] = -0.5 / (host.grid.hx * host.grid.hx) * (8.0 * ksi[l - 1] - ksi[l - 2]);
                            continue;
                        }
                        else if (host.xbc == 1) { // periodic
                            if (i == 0 && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = host.grid.nx - 1 + host.grid.offset * j;
                                omega_new[l] = InnerComputing(ll);
                                continue;
                            }
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = 1 + host.grid.offset * j;
                                omega_new[l] = InnerComputing(ll);
                                continue;
                            }
                        }
                        {
                            omega_new[l] = 0;
                            omega_new[l] = 0;
                        }
                    }
                }
            }
        }
    }

    void vorticity_full(double* omega_new, double* omega, double* ksi, double* T, double* C)
    {
        auto InnerComputing = [&](unsigned int l) {
            return omega[l] + host.tau * (
                (dx1(l, ksi) * dy1(l, omega) - dy1(l, ksi) * dx1(l, omega)) //nonlinear term
                + (dx2(l, omega) + dy2(l, omega)) /** host.physics.Pr*/

                + host.physics.grav_y * host.physics.Ra / host.physics.Pr * (dx1(l, T))
                - host.physics.grav_x * host.physics.Ra / host.physics.Pr * (dy1(l, T))

                + host.physics.grav_y * host.physics.Rad / (host.physics.Pr * host.physics.Le) * (dx1(l, C))
                - host.physics.grav_x * host.physics.Rad / (host.physics.Pr * host.physics.Le) * (dy1(l, C))
                );
            };

        for (unsigned int j = 0; j <= host.grid.ny; ++j) {
            for (unsigned int i = 0; i <= host.grid.nx; ++i) {
                unsigned int l = i + host.grid.offset * j;

                if (l < host.grid.N) {
                    /* INNER */
                    if (i > 0 && i < host.grid.nx && j > 0 && j < host.grid.ny) {
                        omega_new[l] = InnerComputing(l);
                    }
                    else {
                        if (j == 0 && (i > 0 && i < host.grid.nx)) {
                            omega_new[l] = -0.5 / (host.grid.hy * host.grid.hy) * (8.0 * ksi[l + host.grid.offset] - ksi[l + host.grid.offset * 2]);
                            continue;
                        }
                        else if (j == host.grid.ny && (i > 0 && i < host.grid.nx)) {
                            omega_new[l] = -0.5 / (host.grid.hy * host.grid.hy) * (8.0 * ksi[l - host.grid.offset] - ksi[l - host.grid.offset * 2]);
                            continue;
                        }

                        if (host.xbc == 0) { // closed
                            if (i == 0 && (j > 0 && j < host.grid.ny))
                                omega_new[l] = -0.5 / (host.grid.hx * host.grid.hx) * (8.0 * ksi[l + 1] - ksi[l + 2]);
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny))
                                omega_new[l] = -0.5 / (host.grid.hx * host.grid.hx) * (8.0 * ksi[l - 1] - ksi[l - 2]);
                            continue;
                        }
                        else if (host.xbc == 1) { // periodic
                            if (i == 0 && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = host.grid.nx - 1 + host.grid.offset * j;
                                omega_new[l] = InnerComputing(ll);
                                continue;
                            }
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = 1 + host.grid.offset * j;
                                omega_new[l] = InnerComputing(ll);
                                continue;
                            }
                        }
                        {
                            omega_new[l] = 0;
                            omega_new[l] = 0;
                        }
                    }
                }
            }
        }
    }


    void vorticity_Soret(double *omega_new, double *omega, double *ksi, double *T, double *C)
    {
        auto InnerComputing = [&](unsigned int l) {
            return omega[l] + host.tau * (
                (dx1(l, ksi) * dy1(l, omega) - dy1(l, ksi) * dx1(l, omega)) //nonlinear term
                + (dx2(l, omega) + dy2(l, omega)) /** host.physics.Pr*/

                + host.physics.grav_y * host.physics.Ra / host.physics.Pr * (dx1(l, T) /*- host.physics.density_x*/)
                - host.physics.grav_x * host.physics.Ra / host.physics.Pr * (dy1(l, T) /*- host.physics.density_y*/)

                + host.physics.grav_y * host.physics.Ra / host.physics.Pr * (dx1(l, C) /*- host.physics.density_x*/)
                - host.physics.grav_x * host.physics.Ra / host.physics.Pr * (dy1(l, C) /*- host.physics.density_y*/)
                );
        };

        for (unsigned int j = 0; j <= host.grid.ny; ++j) {
            for (unsigned int i = 0; i <= host.grid.nx; ++i) {
                unsigned int l = i + host.grid.offset * j;

                if (l < host.grid.N) {
                    /* INNER */
                    if (i > 0 && i < host.grid.nx && j > 0 && j < host.grid.ny) {
                        omega_new[l] = InnerComputing(l);
                    }
                    else {
                        if (j == 0 && (i > 0 && i < host.grid.nx)) {
                            omega_new[l] = -0.5 / (host.grid.hy * host.grid.hy) * (8.0 * ksi[l + host.grid.offset] - ksi[l + host.grid.offset * 2]);
                            continue;
                        }
                        else if (j == host.grid.ny && (i > 0 && i < host.grid.nx)) {
                            omega_new[l] = -0.5 / (host.grid.hy * host.grid.hy) * (8.0 * ksi[l - host.grid.offset] - ksi[l - host.grid.offset * 2]);
                            continue;
                        }

                        if (host.xbc == 0) { // closed
                            if (i == 0 && (j > 0 && j < host.grid.ny))
                                omega_new[l] = -0.5 / (host.grid.hx * host.grid.hx) * (8.0 * ksi[l + 1] - ksi[l + 2]);
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny))
                                omega_new[l] = -0.5 / (host.grid.hx * host.grid.hx) * (8.0 * ksi[l - 1] - ksi[l - 2]);
                            continue;
                        }
                        else if (host.xbc == 1) { // periodic
                            if (i == 0 && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = host.grid.nx - 1 + host.grid.offset * j;
                                omega_new[l] = InnerComputing(ll);
                                continue;
                            }
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = 1 + host.grid.offset * j;
                                omega_new[l] = InnerComputing(ll);
                                continue;
                            }
                        }
                        {
                            omega_new[l] = 0;
                            omega_new[l] = 0;
                        }
                    }
                }
            }
        }
    }
    void vorticity_Soret_ternary(double* omega_new, double* omega, double* ksi, double* T, double* C, double *C2)
    {
        auto InnerComputing = [&](unsigned int l) {
            return omega[l] + host.tau * (
                (dx1(l, ksi) * dy1(l, omega) - dy1(l, ksi) * dx1(l, omega)) //nonlinear term
                + (dx2(l, omega) + dy2(l, omega)) /** host.physics.Pr*/

                + host.physics.grav_y * host.physics.Ra / host.physics.Pr * (dx1(l, T))
                - host.physics.grav_x * host.physics.Ra / host.physics.Pr * (dy1(l, T))

                + host.physics.grav_y * host.physics.Ra / host.physics.Pr * (dx1(l, C))
                - host.physics.grav_x * host.physics.Ra / host.physics.Pr * (dy1(l, C))

                + host.physics.grav_y * host.physics.Ra / host.physics.Pr * (dx1(l, C2))
                - host.physics.grav_x * host.physics.Ra / host.physics.Pr * (dy1(l, C2))
                );
            };

        for (unsigned int j = 0; j <= host.grid.ny; ++j) {
            for (unsigned int i = 0; i <= host.grid.nx; ++i) {
                unsigned int l = i + host.grid.offset * j;

                if (l < host.grid.N) {
                    /* INNER */
                    if (i > 0 && i < host.grid.nx && j > 0 && j < host.grid.ny) {
                        omega_new[l] = InnerComputing(l);
                    }
                    else {
                        if (j == 0 && (i > 0 && i < host.grid.nx)) {
                            omega_new[l] = -0.5 / (host.grid.hy * host.grid.hy) * (8.0 * ksi[l + host.grid.offset] - ksi[l + host.grid.offset * 2]);
                            continue;
                        }
                        else if (j == host.grid.ny && (i > 0 && i < host.grid.nx)) {
                            omega_new[l] = -0.5 / (host.grid.hy * host.grid.hy) * (8.0 * ksi[l - host.grid.offset] - ksi[l - host.grid.offset * 2]);
                            continue;
                        }

                        if (host.xbc == 0) { // closed
                            if (i == 0 && (j > 0 && j < host.grid.ny))
                                omega_new[l] = -0.5 / (host.grid.hx * host.grid.hx) * (8.0 * ksi[l + 1] - ksi[l + 2]);
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny))
                                omega_new[l] = -0.5 / (host.grid.hx * host.grid.hx) * (8.0 * ksi[l - 1] - ksi[l - 2]);
                            continue;
                        }
                        else if (host.xbc == 1) { // periodic
                            if (i == 0 && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = host.grid.nx - 1 + host.grid.offset * j;
                                omega_new[l] = InnerComputing(ll);
                                continue;
                            }
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = 1 + host.grid.offset * j;
                                omega_new[l] = InnerComputing(ll);
                                continue;
                            }
                        }
                        {
                            omega_new[l] = 0;
                            omega_new[l] = 0;
                        }
                    }
                }
            }
        }
    }


    void poisson_stream(double* ksi_new, double* ksi, double* omega)
    {
        double tau = 0.1 * host.grid.hx * host.grid.hy; // Вычисляем tau

        auto InnerComputing = [&](unsigned int l) {
            return ksi[l] + tau * (dx2(l, ksi) + dy2(l, ksi) + omega[l]);
        };

        for (unsigned int j = 0; j <= host.grid.ny; ++j) {
            for (unsigned int i = 0; i <= host.grid.nx; ++i) {
                unsigned int l = i + host.grid.offset * j;

                if (l < host.grid.N) {
                    /* INNER */
                    if (i > 0 && i < host.grid.nx && j > 0 && j < host.grid.ny) {
                        ksi_new[l] = InnerComputing(l);
                    }
                    else {
                        if (j == 0 /*&& (i > 0 && i < host.grid.nx)*/) {
                            ksi_new[l] = 0.0;
                            continue;
                        }
                        else if (j == host.grid.ny /*&& (i > 0 && i < host.grid.nx)*/) {
                            ksi_new[l] = 0.0;
                            continue;
                        }

                        if (host.xbc == 0) { // closed
                            if (i == 0 && (j > 0 && j < host.grid.ny))
                                ksi_new[l] = 0.0;
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny))
                                ksi_new[l] = 0.0;
                            continue;
                        }
                        else if (host.xbc == 1) { // periodic
                            if (i == 0 && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = host.grid.nx - 1 + host.grid.offset * j;
                                ksi_new[l] = InnerComputing(ll);
                                continue;
                            }
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = 1 + host.grid.offset * j;
                                ksi_new[l] = InnerComputing(ll);
                                continue;
                            }
                        }
                        {
                            ksi_new[l] = 0;
                        }
                    }
                }
            }
        }
    }

    void poisson_stream_v2(double* ksi_new, double* ksi, double* omega)
    {
        double tau = 0.25 * host.grid.hx * host.grid.hy; // Вычисляем tau

        auto InnerComputing = [&](unsigned int l) {
            return 0.25 * (ksi[l - 1] + ksi[l + 1] + ksi[l + host.grid.offset] + ksi[l - host.grid.offset])
                + 0.25 * host.grid.hx * host.grid.hy * omega[l];
        };

        for (unsigned int j = 0; j <= host.grid.ny; ++j) {
            for (unsigned int i = 0; i <= host.grid.nx; ++i) {
                unsigned int l = i + host.grid.offset * j;

                //if (l < host.grid.N)
                {
                    /* INNER */
                    if (i > 0 && i < host.grid.nx && j > 0 && j < host.grid.ny) {
                        ksi_new[l] = InnerComputing(l);
                    }
                    else {
                        if (j == 0 /*&& (i > 0 && i < host.grid.nx)*/) {
                            ksi_new[l] = 0.0;
                            continue;
                        }
                        else if (j == host.grid.ny /*&& (i > 0 && i < host.grid.nx)*/) {
                            ksi_new[l] = 0.0;
                            continue;
                        }

                        if (host.xbc == 0) { // closed
                            if (i == 0 && (j > 0 && j < host.grid.ny))
                                ksi_new[l] = 0.0;
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny))
                                ksi_new[l] = 0.0;
                            continue;
                        }
                        else if (host.xbc == 1) { // periodic
                            if (i == 0 && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = host.grid.nx - 1 + host.grid.offset * j;
                                ksi_new[l] = InnerComputing(ll);
                                continue;
                            }
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = 1 + host.grid.offset * j;
                                ksi_new[l] = InnerComputing(ll);
                                continue;
                            }
                        }
                        {
                            ksi_new[l] = 0;
                        }
                    }
                }
            }
        }
    }


    void temperature_2d(double* T, double* T0, double* ksi)
    {
        auto InnerComputing = [&](unsigned int l) {
            return T0[l] + host.tau * (
                -dy1(l, ksi) * dx1(l, T0) + dx1(l, ksi) * dy1(l, T0)
                + (VX_ * host.physics.density_x + VY_ * host.physics.density_y)
                + (dx2(l, T0) + dy2(l, T0)) / host.physics.Pr
                );
        };

        for (unsigned int j = 0; j <= host.grid.ny; ++j) {
            for (unsigned int i = 0; i <= host.grid.nx; ++i) {
                unsigned int l = i + host.grid.offset * j;

                if (l < host.grid.N) {
                    /* INNER */
                    if (i > 0 && i < host.grid.nx && j > 0 && j < host.grid.ny) {
                        T[l] = InnerComputing(l);
                    }
                    else {
                        if (j == 0) {
                            T[l] = 0.0;
                            continue;
                        }
                        else if (j == host.grid.ny) {
                            T[l] = 0.0;
                            continue;
                        }

                        if (host.xbc == 0) { // closed
                            if (i == 0 && (j > 0 && j < host.grid.ny)) {
                                T[l] = dx1_eq_0_forward(l, T0);
                                continue;
                            }
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny)) {
                                T[l] = dx1_eq_0_back(l, T0);
                                continue;
                            }
                        }
                        else if (host.xbc == 1) { // periodic
                            if (i == 0 && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = host.grid.nx - 1 + host.grid.offset * j;
                                T[l] = InnerComputing(ll);
                                continue;
                            }
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = 1 + host.grid.offset * j;
                                T[l] = InnerComputing(ll);
                                continue;
                            }
                        }

                        T[l] = 0;
                    }
                }
            }
        }
    }
    void temperature_2d_full(double* T, double* T0, double* ksi)
    {
        auto InnerComputing = [&](unsigned int l) {
            return T0[l] + host.tau * (
                -dy1(l, ksi) * dx1(l, T0) + dx1(l, ksi) * dy1(l, T0)
                + (dx2(l, T0) + dy2(l, T0)) / host.physics.Pr
                );
        };

        for (unsigned int j = 0; j <= host.grid.ny; ++j) {
            for (unsigned int i = 0; i <= host.grid.nx; ++i) {
                unsigned int l = i + host.grid.offset * j;

                if (l < host.grid.N) {
                    /* INNER */
                    if (i > 0 && i < host.grid.nx && j > 0 && j < host.grid.ny) {
                        T[l] = InnerComputing(l);
                    }
                    else {
                        if (j == 0) {
                            T[l] = 1.0;
                            continue;
                        }
                        else if (j == host.grid.ny) {
                            T[l] = 0.0;
                            continue;
                        }

                        if (host.xbc == 0) { // closed
                            if (i == 0 && (j > 0 && j < host.grid.ny)) {
                                T[l] = dx1_eq_0_forward(l, T0);
                                continue;
                            }
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny)) {
                                T[l] = dx1_eq_0_back(l, T0);
                                continue;
                            }
                        }
                        else if (host.xbc == 1) { // periodic
                            if (i == 0 && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = host.grid.nx - 1 + host.grid.offset * j;
                                T[l] = InnerComputing(ll);
                                continue;
                            }
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = 1 + host.grid.offset * j;
                                T[l] = InnerComputing(ll);
                                continue;
                            }
                        }

                        T[l] = 0;
                    }
                }
            }
        }
    }


    void temperature_2d_flux(double* T, double* T0, double* ksi)
    {
        auto InnerComputing = [&](unsigned int l) {
            return T0[l] + host.tau * (
                -dy1(l, ksi) * dx1(l, T0) + dx1(l, ksi) * dy1(l, T0)
                + (VX_ * host.physics.density_x + VY_ * host.physics.density_y)
                + (dx2(l, T0) + dy2(l, T0)) / host.physics.Pr
                );
        };

        for (unsigned int j = 0; j <= host.grid.ny; ++j) {
            for (unsigned int i = 0; i <= host.grid.nx; ++i) {
                unsigned int l = i + host.grid.offset * j;

                if (l < host.grid.N) {
                    /* INNER */
                    if (i > 0 && i < host.grid.nx && j > 0 && j < host.grid.ny) {
                        T[l] = InnerComputing(l);
                    }
                    else {
                        if (j == 0) {
                            T[l] = dy1_eq_0_up(l, T0);
                            continue;
                        }
                        else if (j == host.grid.ny) {
                            T[l] = dy1_eq_0_down(l, T0);
                            continue;
                        }

                        if (host.xbc == 0) { // closed
                            if (i == 0 && (j > 0 && j < host.grid.ny)) {
                                T[l] = dx1_eq_0_forward(l, T0);
                                continue;
                            }
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny)) {
                                T[l] = dx1_eq_0_back(l, T0);
                                continue;
                            }
                        }
                        else if (host.xbc == 1) { // periodic
                            if (i == 0 && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = host.grid.nx - 1 + host.grid.offset * j;
                                T[l] = InnerComputing(ll);
                                continue;
                            }
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = 1 + host.grid.offset * j;
                                T[l] = InnerComputing(ll);
                                continue;
                            }
                        }

                        T[l] = 0;
                    }
                }
            }
        }
    }
    void temperature_2d_flux_full(double* T, double* T0, double* ksi)
    {
        auto InnerComputing = [&](unsigned int l) {
            return T0[l] + host.tau * (
                -dy1(l, ksi) * dx1(l, T0) + dx1(l, ksi) * dy1(l, T0)
                + (dx2(l, T0) + dy2(l, T0)) / host.physics.Pr
                );
        };

        for (unsigned int j = 0; j <= host.grid.ny; ++j) {
            for (unsigned int i = 0; i <= host.grid.nx; ++i) {
                unsigned int l = i + host.grid.offset * j;

                if (l < host.grid.N) {
                    /* INNER */
                    if (i > 0 && i < host.grid.nx && j > 0 && j < host.grid.ny) {
                        T[l] = InnerComputing(l);
                    }
                    else {
                        if (j == 0) {
                            T[l] = dy1_eq_0_up(l, T0) - (-1 * host.grid.hy * 2.0 / 3.0);
                            continue;
                        }
                        else if (j == host.grid.ny) {
                            T[l] = dy1_eq_0_down(l, T0) + (-1 * host.grid.hy * 2.0 / 3.0);
                            continue;
                        }

                        if (host.xbc == 0) { // closed
                            if (i == 0 && (j > 0 && j < host.grid.ny)) {
                                T[l] = dx1_eq_0_forward(l, T0);
                                continue;
                            }
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny)) {
                                T[l] = dx1_eq_0_back(l, T0);
                                continue;
                            }
                        }
                        else if (host.xbc == 1) { // periodic
                            if (i == 0 && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = host.grid.nx - 1 + host.grid.offset * j;
                                T[l] = InnerComputing(ll);
                                continue;
                            }
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = 1 + host.grid.offset * j;
                                T[l] = InnerComputing(ll);
                                continue;
                            }
                        }

                        T[l] = 0;
                    }
                }
            }
        }
    }


    void concentration_2d(double* C, double* C0, double* ksi)
    {
        auto InnerComputing = [&](unsigned int l) {
            return C0[l] + host.tau * (
                -dy1(l, ksi) * dx1(l, C0) + dx1(l, ksi) * dy1(l, C0)
                + (VX_ * host.physics.density_x + VY_ * host.physics.density_y)
                + (dx2(l, C0) + dy2(l, C0)) / (host.physics.Le * host.physics.Pr)
                );
        };

        for (unsigned int j = 0; j <= host.grid.ny; ++j) {
            for (unsigned int i = 0; i <= host.grid.nx; ++i) {
                unsigned int l = i + host.grid.offset * j;

                if (l < host.grid.N) {
                    /* INNER */
                    if (i > 0 && i < host.grid.nx && j > 0 && j < host.grid.ny) {
                        C[l] = InnerComputing(l);
                    }
                    else {
                        if (j == 0) {
                            C[l] = dy1_eq_0_up(l, C0);
                            continue;
                        }
                        else if (j == host.grid.ny) {
                            C[l] = dy1_eq_0_down(l, C0);
                            continue;
                        }

                        if (host.xbc == 0) { // closed
                            if (i == 0 && (j > 0 && j < host.grid.ny)) {
                                C[l] = dx1_eq_0_forward(l, C0);
                                continue;
                            }
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny)) {
                                C[l] = dx1_eq_0_back(l, C0);
                                continue;
                            }
                        }
                        else if (host.xbc == 1) { // periodic
                            if (i == 0 && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = host.grid.nx - 1 + host.grid.offset * j;
                                C[l] = InnerComputing(ll);
                                continue;
                            }
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = 1 + host.grid.offset * j;
                                C[l] = InnerComputing(ll);
                                continue;
                            }
                        }

                        C[l] = 0;
                    }
                }
            }
        }
    }
    void concentration_2d_full(double* C, double* C0, double* ksi)
    {
        auto InnerComputing = [&](unsigned int l) {
            return C0[l] + host.tau * (
                -dy1(l, ksi) * dx1(l, C0) + dx1(l, ksi) * dy1(l, C0)
                + (dx2(l, C0) + dy2(l, C0)) / (host.physics.Le * host.physics.Pr)
                );
        };

        for (unsigned int j = 0; j <= host.grid.ny; ++j) {
            for (unsigned int i = 0; i <= host.grid.nx; ++i) {
                unsigned int l = i + host.grid.offset * j;

                if (l < host.grid.N) {
                    /* INNER */
                    if (i > 0 && i < host.grid.nx && j > 0 && j < host.grid.ny) {
                        C[l] = InnerComputing(l);
                    }
                    else {
                        if (j == 0) {
                            C[l] = dy1_eq_0_up(l, C0) - (-1 * host.grid.hy * 2.0 / 3.0);
                            continue;
                        }
                        else if (j == host.grid.ny) {
                            C[l] = dy1_eq_0_down(l, C0) + (-1 * host.grid.hy * 2.0 / 3.0);
                            continue;
                        }

                        if (host.xbc == 0) { // closed
                            if (i == 0 && (j > 0 && j < host.grid.ny)) {
                                C[l] = dx1_eq_0_forward(l, C0);
                                continue;
                            }
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny)) {
                                C[l] = dx1_eq_0_back(l, C0);
                                continue;
                            }
                        }
                        else if (host.xbc == 1) { // periodic
                            if (i == 0 && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = host.grid.nx - 1 + host.grid.offset * j;
                                C[l] = InnerComputing(ll);
                                continue;
                            }
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = 1 + host.grid.offset * j;
                                C[l] = InnerComputing(ll);
                                continue;
                            }
                        }

                        C[l] = 0;
                    }
                }
            }
        }
    }

    void concentration_2d_full_Soret(double *C, double *C0, double *T0, double *ksi)
    {
        auto InnerComputing = [&](unsigned int l) {
            return C0[l] + host.tau * (
                -dy1(l, ksi) * dx1(l, C0) + dx1(l, ksi) * dy1(l, C0)
                + ((dx2(l, C0) + dy2(l, C0))
                    - (dx2(l, T0) + dy2(l, T0)) * host.physics.psi) / host.physics.Sc
                );
        };

        for (unsigned int j = 0; j <= host.grid.ny; ++j) {
            for (unsigned int i = 0; i <= host.grid.nx; ++i) {
                unsigned int l = i + host.grid.offset * j;

                if (l < host.grid.N) {
                    /* INNER */
                    if (i > 0 && i < host.grid.nx && j > 0 && j < host.grid.ny) {
                        C[l] = InnerComputing(l);
                    }
                    else {
                        if (j == 0) {
                            C[l] = dy1_eq_0_up(l, C0) - host.physics.psi * (dy1_up(l, T0) * host.grid.hy * 2.0 / 3.0);
                            continue;
                        }
                        else if (j == host.grid.ny) {
                            C[l] = dy1_eq_0_down(l, C0) + host.physics.psi * (dy1_down(l, T0) * host.grid.hy * 2.0 / 3.0);
                            continue;
                        }

                        if (host.xbc == 0) { // closed
                            if (i == 0 && (j > 0 && j < host.grid.ny)) {
                                C[l] = dx1_eq_0_forward(l, C0) - host.physics.psi * (dx1_forward(l, T0) * host.grid.hx * 2.0 / 3.0);
                                continue;
                            }
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny)) {
                                C[l] = dx1_eq_0_back(l, C0) + host.physics.psi * (dx1_back(l, T0) * host.grid.hx * 2.0 / 3.0);
                                continue;
                            }
                        }
                        else if (host.xbc == 1) { // periodic
                            if (i == 0 && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = host.grid.nx - 1 + host.grid.offset * j;
                                C[l] = InnerComputing(ll);
                                continue;
                            }
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = 1 + host.grid.offset * j;
                                C[l] = InnerComputing(ll);
                                continue;
                            }
                        }

                        C[l] = 0;
                    }
                }
            }
        }
    }

    void concentration_2d_full_Soret(double* C, double* C0, double* T0, double* ksi, double Sc, double psi)
    {
        auto InnerComputing = [&](unsigned int l) {
            return C0[l] + host.tau * (
                -dy1(l, ksi) * dx1(l, C0) + dx1(l, ksi) * dy1(l, C0)
                + ((dx2(l, C0) + dy2(l, C0))
                    - (dx2(l, T0) + dy2(l, T0)) * psi) / Sc
                );
        };

        for (unsigned int j = 0; j <= host.grid.ny; ++j) {
            for (unsigned int i = 0; i <= host.grid.nx; ++i) {
                unsigned int l = i + host.grid.offset * j;

                if (l < host.grid.N) {
                    /* INNER */
                    if (i > 0 && i < host.grid.nx && j > 0 && j < host.grid.ny) {
                        C[l] = InnerComputing(l);
                    }
                    else {
                        if (j == 0) {
                            C[l] = dy1_eq_0_up(l, C0) - psi * (dy1_up(l, T0) * host.grid.hy * 2.0 / 3.0);
                            continue;
                        }
                        else if (j == host.grid.ny) {
                            C[l] = dy1_eq_0_down(l, C0) + psi * (dy1_down(l, T0) * host.grid.hy * 2.0 / 3.0);
                            continue;
                        }

                        if (host.xbc == 0) { // closed
                            if (i == 0 && (j > 0 && j < host.grid.ny)) {
                                C[l] = dx1_eq_0_forward(l, C0) - psi * (dx1_forward(l, T0) * host.grid.hx * 2.0 / 3.0);
                                continue;
                            }
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny)) {
                                C[l] = dx1_eq_0_back(l, C0) + psi * (dx1_back(l, T0) * host.grid.hx * 2.0 / 3.0);
                                continue;
                            }
                        }
                        else if (host.xbc == 1) { // periodic
                            if (i == 0 && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = host.grid.nx - 1 + host.grid.offset * j;
                                C[l] = InnerComputing(ll);
                                continue;
                            }
                            if (i == host.grid.nx && (j > 0 && j < host.grid.ny)) {
                                unsigned int ll = 1 + host.grid.offset * j;
                                C[l] = InnerComputing(ll);
                                continue;
                            }
                        }

                        C[l] = 0;
                    }
                }
            }
        }
    }


    void swap_one(double* f_old, double* f_new)
    {
        for (unsigned int l = 0; l < host.grid.N; l++)
        {
            f_old[l] = f_new[l];
        }
    }

    void swap_three(double* f_old, double* f_new, double* f2_old, double* f2_new, double* f3_old, double* f3_new)
    {
        for (unsigned int l = 0; l < host.grid.N; l++)
        {
            f_old[l] = f_new[l];
            f2_old[l] = f2_new[l];
            f3_old[l] = f3_new[l];
        }
    }
    void swap_four(double* f_old, double* f_new, double* f2_old, double* f2_new, double* f3_old, double* f3_new, double* f4_old, double* f4_new)
    {
        for (unsigned int l = 0; l < host.grid.N; l++)
        {
            f_old[l] = f_new[l];
            f2_old[l] = f2_new[l];
            f3_old[l] = f3_new[l];
            f4_old[l] = f4_new[l];
        }
    }


    struct CuPoisson
    {
        unsigned int k = 0;
        double eps = 0, res = 0, res0 = 0;
        double eps_iter = 1e-5;

        void solve(double *ksi, double *ksi0, double *omega)
        {
            k = 0;
            eps = 1.0;
            res = 0.0;
            res0 = 0.0;

            auto reduce = [this](double* f)
            {
                double s = 0;
                for (unsigned int l = 0; l < host.grid.N; l++)
                    s += abs(f[l]);
                return s;
            };


            for (k = 1; k < 100000; k++)
            {
                poisson_stream(ksi, ksi0, omega);
                res = reduce(ksi);
                eps = abs(res - res0) / (res0 + 1e-5);
                res0 = res;

                std::swap(ksi, ksi0);

                if (eps < eps_iter)	break;
                if (k % 1000 == 0) std::cout << "k = " << k << ", eps = " << eps << std::endl;
            }
            //if (k > 100) std::cout << "device k = " << k << ", eps = " << eps << std::endl;
        }
    };

    class ExplicitStream
    {
        CuPoisson poisson;

    public:
        void step(Arrays& fields)
        {
            //vorticity(fields.omega, fields.omega0, fields.ksi, fields.T, fields.C);
            //temperature_2d_flux(fields.T, fields.T0, fields.ksi);
            //concentration_2d(fields.C, fields.C0, fields.ksi);

            //vorticity_full(fields.omega, fields.omega0, fields.ksi, fields.T, fields.C);
            //temperature_2d_flux_full(fields.T, fields.T0, fields.ksi);
            //concentration_2d_full(fields.C, fields.C0, fields.ksi);

            //temperature_2d_full(fields.T, fields.T0, fields.ksi);
            //concentration_2d_full(fields.C, fields.C0, fields.ksi);

            //vorticity_Soret(fields.omega, fields.omega0, fields.ksi, fields.T, fields.C);
            //temperature_2d_flux_full(fields.T, fields.T0, fields.ksi);
            ////temperature_2d_full(fields.T, fields.T0, fields.ksi);
            //concentration_2d_full_Soret(fields.C, fields.C0, fields.T0, fields.ksi);
            //swap_three(fields.omega0, fields.omega, fields.T0, fields.T, fields.C0, fields.C);

            vorticity_Soret_ternary(fields.omega, fields.omega0, fields.ksi, fields.T, fields.C, fields.C2);
            //temperature_2d_flux_full(fields.T, fields.T0, fields.ksi);
            temperature_2d_full(fields.T, fields.T0, fields.ksi);
            concentration_2d_full_Soret(fields.C, fields.C0, fields.T0, fields.ksi,
                host.physics.Sc, host.physics.psi);
            //concentration_2d_full_Soret(fields.C2, fields.C20, fields.T0, fields.ksi, host.physics.Sc2, host.physics.psi2);
            swap_four(fields.omega0, fields.omega, fields.T0, fields.T,
                fields.C0, fields.C, fields.C20, fields.C2);

            poisson.solve(fields.ksi, fields.ksi0, fields.omega);
        }
    };
}