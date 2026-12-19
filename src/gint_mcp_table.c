/*
 * ============================================================================
 * gint_mcp_table.c  --  Built-in synthetic Model Core Potential (MCP) registry
 * ============================================================================
 * PUBLIC RELEASE STUB (Apache-2.0):
 *   Contains ONLY the synthetic unit-test entry "DEMO-MCP-C" (no third-party
 *   proprietary MCP parameter tables are bundled in this distribution).
 *
 *   Runtime MCP definitions can be loaded from user-provided `.gmcp` files via
 *   `gint_basis_db_load_gmcp()` / `gint_ffi_load_gmcp()`, or passed directly
 *   as `GintMcpAtomDef` structs. Users holding a local GAMESS-US license may
 *   optionally regenerate this file from their local `auxdata/MCP` directory
 *   via `tools/gms_mcp2c.py`.
 * ============================================================================
 */
#include "gint_mcp.h"
#include <ctype.h>
#include <stddef.h>
#include <string.h>

static int ci_eq(const char *a, const char *b) {
    if (!a || !b) return 0;
    while (*a && *b) {
        if (tolower((unsigned char)*a) != tolower((unsigned char)*b)) return 0;
        a++; b++;
    }
    return *a == '\0' && *b == '\0';
}

/* Synthetic minimal test entry for unit tests (not a physical parameterization) */
static const GintMcpLocalTerm g_demo_c_loc[] = {
    { 0, 0.50, 2.00 },
    { 1, 0.25, 1.20 }
};
static const double g_demo_c_1s_exp[]  = { 15.0, 4.5, 1.8 };
static const double g_demo_c_1s_coef[] = { 0.25, 0.55, 0.30 };
static const GintMcpCoreOrb g_demo_c_cores[] = {
    { 0, 22.0, 3, g_demo_c_1s_exp, g_demo_c_1s_coef }
};

static const GintMcpAtomDef g_demo_c_def = {
    "DEMO-MCP-C",
    6,
    4.0,
    true,
    true,
    2, g_demo_c_loc,
    1, g_demo_c_cores
};

static const char *const g_families[] = { "DEMO-MCP" };

int gint_mcp_family_count(void) {
    return 1;
}

const char *gint_mcp_family_name(int index) {
    if (index < 0 || index >= 1) return NULL;
    return g_families[index];
}

const GintMcpAtomDef *gint_mcp_find(const char *family, int z_atomic) {
    if (!family) return NULL;
    if (ci_eq(family, "DEMO-MCP") && z_atomic == 6) return &g_demo_c_def;
    return NULL;
}

const GintMcpAtomDef *gint_mcp_find_symbol(const char *family, const char *symbol) {
    if (!family || !symbol) return NULL;
    if (ci_eq(family, "DEMO-MCP") && ci_eq(symbol, "C")) return &g_demo_c_def;
    return NULL;
}

const GintMcpAtomDef *gint_mcp_find_builtin(const char *name) {
    if (!name) return NULL;
    if (ci_eq(name, "DEMO-MCP-C")) return &g_demo_c_def;
    return NULL;
}

int gint_mcp_builtin_count(void) {
    return 1;
}

const GintMcpAtomDef *gint_mcp_builtin_at(int index) {
    if (index == 0) return &g_demo_c_def;
    return NULL;
}
