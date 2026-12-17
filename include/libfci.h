/* This program is free software. It comes without any warranty, to the extent
 * permitted by applicable law. You may use it, redistribute it and/or modify
 * it, in whole or in part, provided that you do so at your own risk and do not
 * hold the developers or copyright holders liable for any claim, damages, or
 * other liabilities arising in connection with the software.
 */

#ifndef LIBFCI_H
#define LIBFCI_H

#ifdef __cplusplus
extern "C" {
#endif

/* Optional LIBFCI_ENABLE_ENSEMBLE API. Real spatial matrices in column-major
 * order, chemists' ERIs as for libfci_solve.
 * Create one context per fixed orbital basis. All tolerances are absolute;
 * gap and energies are in Hartree. The caller must rebuild the field at
 * exactly the returned density (no additional mixing). */
typedef struct libfci_ensemble libfci_ensemble;
/* One spin-summed block for RKS, two consecutive blocks (alpha, beta)
 * for UKS or high-spin ROKS. ms2 = N_alpha - N_beta. Restricted orbitals
 * (restricted = 1) select S = Ms, UKS (restricted = 0) fixes only Ms.
 * The ERI buffer holds one spatial block for restricted orbitals, or
 * three consecutive blocks (aa, ab, bb) for unrestricted orbitals.
 * All step matrices h1, input and density hold nspins*norb*norb entries. */
int libfci_ensemble_create_blocks(libfci_ensemble **ctx, int nspins,
                                  int restricted, int norb, int nelec, int ms2,
                                  const double *eri, double gap, char *error,
                                  int len);
/* RKS singlet convenience entry point. */
int libfci_ensemble_create(libfci_ensemble **ctx, int norb, int nelec,
                           const double *eri, double gap, char *error, int len);
/* verified=0 returns a trial density, not a convergence certificate.
 * residual=-1 if the previously predicted ensemble cannot be transported.
 * At verification, weights points to rank ascending eigenvalues owned by
 * ctx, valid until the next step or destroy. */
int libfci_ensemble_step(libfci_ensemble *ctx, const double *h1,
                         const double *input, double inactive,
                         double eps_energy, double eps_rdm, double *energy,
                         double *density, int *verified, double *residual,
                         int *rank, double *width, const double **weights,
                         char *error, int len);
void libfci_ensemble_destroy(libfci_ensemble *ctx);

int libfci_solve(int nspins, int norb, int nelec, int ms2, const double *h1_a,
                 const double *h1_b, const double *eri_aa,
                 const double *eri_ab, const double *eri_bb, int max_iter,
                 double threshold, int pspace, int project_spin, int verbose,
                 double *energy, double *rdm1_a, double *rdm1_b,
                 char *err_msg, int err_msg_len);

int cp2k_fci_solve(int nspins, int norb, int nelec, int ms2,
                   const double *h1_a, const double *h1_b,
                   const double *eri_aa, const double *eri_ab,
                   const double *eri_bb, int max_iter, double threshold,
                   int pspace, int project_spin, int verbose, double *energy,
                   double *rdm1_a, double *rdm1_b, char *err_msg,
                   int err_msg_len);

#ifdef __cplusplus
}
#endif

#endif
