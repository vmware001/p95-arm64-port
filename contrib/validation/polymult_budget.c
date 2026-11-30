/* Check ARM64 NEON polymult's byte budget and exact output on either side
 * of the default one-pass/two-pass boundary. See README.md for build steps. */
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include "gwnum.h"
#include "polymult.h"
#include "cpuid.h"

static int check_product(gwhandle *gw, pmhandle *pm, size_t n) {
	size_t out_size = 2 * n - 1;
	gwnum *left = calloc(n, sizeof(*left));
	gwnum *right = calloc(n, sizeof(*right));
	gwnum *out = calloc(out_size, sizeof(*out));
	int ok = 0;

	if (!left || !right || !out) goto done;
	for (size_t i = 0; i < n; i++) {
		left[i] = gwalloc(gw);
		right[i] = gwalloc(gw);
		if (!left[i] || !right[i]) goto done;
		dbltogw(gw, 1, left[i]);
		dbltogw(gw, i == 0 ? 3 : 2, right[i]);
	}
	for (size_t i = 0; i < out_size; i++) {
		out[i] = gwalloc(gw);
		if (!out[i]) goto done;
	}
	polymult(pm, left, n, right, n, out, out_size, 0);
	for (size_t i = 0; i < out_size; i++) {
		uint32_t words[16];
		long count = gwtobinary(gw, out[i], words, 16);
		size_t terms = i < n ? i + 1 : out_size - i;
		uint32_t expected = (uint32_t)(2 * terms + (i < n));
		if (count != 1 || words[0] != expected) {
			fprintf(stderr, "n=%zu coefficient=%zu expected=%u words=%ld value=%u\n",
			        n, i, expected, count, count > 0 ? words[0] : 0);
			goto done;
		}
	}
	printf("PASS n=%zu poly-FFT=%" PRIu64 " coefficients=%zu\n",
	       n, polymult_fft_size(out_size), out_size);
	ok = 1;
done:
	free(out);
	free(right);
	free(left);
	gwfreeall(gw);
	return ok;
}

int main(void) {
	gwhandle gw;
	pmhandle pm;
	int result = 1;
	gwinit(&gw);
	gwset_polymult_safety_margin(&gw, polymult_safety_margin(8192, 8192));
	if (gwsetup(&gw, 1, 2, 1277, -1)) {
		fprintf(stderr, "gwsetup failed\n");
		gwdone(&gw);
		return result;
	}
	polymult_init(&pm, &gw);
	uint64_t budget = polymult_mem_required(&pm, 4096, 4096, 0);
	if (!(pm.cpu_flags & CPU_SSE2) || pm.two_pass_start != 16384 ||
	    pm.max_pass2_size != 4096 || budget != 589888) {
		fprintf(stderr, "unexpected NEON budget/thresholds: %" PRIu64 ", %u, %u\n",
		        budget, pm.two_pass_start, pm.max_pass2_size);
	} else {
		printf("PASS NEON budget=%" PRIu64 " two_pass_start=%u max_pass2_size=%u\n",
		       budget, pm.two_pass_start, pm.max_pass2_size);
		result = !(check_product(&gw, &pm, 4096) && check_product(&gw, &pm, 8192));
	}
	polymult_done(&pm);
	gwdone(&gw);
	return result;
}
