/*
 * This file is part of Siril, an astronomy image processor.
 * Copyright (C) 2005-2011 Francois Meyer (dulle at free.fr)
 * Copyright (C) 2012-2026 team free-astro (see more in AUTHORS file)
 * Reference site is https://siril.org
 *
 * Siril is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Siril is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with Siril. If not, see <http://www.gnu.org/licenses/>.
 */

#include <glib.h>
#include <math.h>

#include "algos/colors.h"
#include "algos/statistics.h"
#include "core/arithm.h"
#include "core/fast_math.h"
#include "core/gui_iface.h"
#include "core/nde/nde_history.h"
#include "core/op_descriptors.h"
#include "core/processing.h"
#include "core/proto.h"
#include "core/siril_log.h"
#include "filters/ght.h"

/* ---------------------------------------------------------------------- *
 *  NDE serializers (flis-nde-sketch.md §11-§12).  Shared by the GHS and   *
 *  AutoGHS descriptors — both take struct ght_data with a heap            *
 *  *params_ght, which the deserializer allocates; destroy_ght_data frees   *
 *  it.  auto_display_compensation (adc) is serialized because             *
 *  ght_single_image_hook reads it and, when set, applies display ICC      *
 *  compensation to the output pixels (verified in ght_single_image_hook).  *
 *  Runtime context (fit/seq/seqEntry/is_preview) is skipped.              *
 * ---------------------------------------------------------------------- */

static gchar *ght_serialize(gconstpointer user) {
	const struct ght_data *d = user;
	const ght_params *p = d->params_ght;
	GString *kv = nde_kv_start();
	nde_kv_add_float(kv, "B", p->B);
	nde_kv_add_float(kv, "D", p->D);
	nde_kv_add_float(kv, "LP", p->LP);
	nde_kv_add_float(kv, "SP", p->SP);
	nde_kv_add_float(kv, "HP", p->HP);
	nde_kv_add_float(kv, "BP", p->BP);
	/* on-disk value: enum order is frozen by the NDE format — do not reorder */
	nde_kv_add_int(kv, "stretchtype", p->stretchtype);
	nde_kv_add_int(kv, "colourmodel", p->payne_colourstretchmodel);
	nde_kv_add_bool(kv, "do_red", p->do_red);
	nde_kv_add_bool(kv, "do_green", p->do_green);
	nde_kv_add_bool(kv, "do_blue", p->do_blue);
	/* on-disk value: enum order is frozen by the NDE format — do not reorder */
	nde_kv_add_int(kv, "clip_mode", p->clip_mode);
	nde_kv_add_bool(kv, "adc", d->auto_display_compensation);
	if (d->automatic) {
		nde_kv_add_bool(kv, "auto_replay", TRUE);
		nde_kv_add_float(kv, "clipping", d->shadows_clipping);
	}
	return nde_kv_end(kv);
}

static gpointer ght_deserialize(const gchar *blob, int version) {
	if (version > op_desc_ghs.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	ght_params p = { 0 };
	gint64 stretchtype, colourmodel, clip_mode;
	gboolean adc;
	NDE_KV_REQUIRE(kv, nde_kv_get_float(kv, "B", &p.B) &&
	                   nde_kv_get_float(kv, "D", &p.D) &&
	                   nde_kv_get_float(kv, "LP", &p.LP) &&
	                   nde_kv_get_float(kv, "SP", &p.SP) &&
	                   nde_kv_get_float(kv, "HP", &p.HP) &&
	                   nde_kv_get_float(kv, "BP", &p.BP) &&
	                   nde_kv_get_int(kv, "stretchtype", &stretchtype) &&
	                   nde_kv_get_int(kv, "colourmodel", &colourmodel) &&
	                   nde_kv_get_bool(kv, "do_red", &p.do_red) &&
	                   nde_kv_get_bool(kv, "do_green", &p.do_green) &&
	                   nde_kv_get_bool(kv, "do_blue", &p.do_blue) &&
	                   nde_kv_get_int(kv, "clip_mode", &clip_mode) &&
	                   nde_kv_get_bool(kv, "adc", &adc));
	p.stretchtype = (int)stretchtype;
	p.payne_colourstretchmodel = (int)colourmodel;
	p.clip_mode = (clip_mode_t)clip_mode;
	struct ght_data *d = create_ght_data();
	if (d) {
		d->params_ght = malloc(sizeof(ght_params));
		if (!d->params_ght) {
			destroy_ght_data(d);
			g_hash_table_unref(kv);
			return NULL;
		}
		*d->params_ght = p;
		d->auto_display_compensation = adc;
		nde_kv_get_bool(kv, "auto_replay", &d->automatic);
		if (d->automatic && !nde_kv_get_float(kv, "clipping", &d->shadows_clipping)) {
			destroy_ght_data(d);
			d = NULL;
		}
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *ght_check(gconstpointer user) {
	const struct ght_data *d = user;
	const ght_params *p = d->params_ght;
	if (p->clip_mode < CLIP || p->clip_mode > RESCALEGLOBAL)
		return g_strdup(_("Unknown clip mode."));
	if (!(p->BP >= 0.f && p->BP <= 1.f))
		return g_strdup(_("Error: BP must be >= 0.0 and <= 1.0."));
	if (p->stretchtype == STRETCH_LINEAR)
		return NULL;
	if (!(p->B >= -5.f && p->B <= 15.f))
		return g_strdup(_("Error: B must be >= -5.0 and <= 15.0."));
	if (!(p->D >= 0.f && p->D <= 22100.f))
		return g_strdup(_("Error: D must be in the range [0, 22026], which is exp(10) - 1."));
	if (d->automatic && !isfinite(d->shadows_clipping))
		return g_strdup(_("The shadows clipping must be a finite number."));
	if (!(p->SP >= 0.f && p->SP <= 1.f))
		return g_strdup(_("Error: SP must be >= 0.0 and <= 1.0."));
	if (!(p->LP >= 0.f && p->LP <= p->SP))
		return g_strdup(_("Error: LP must be >= 0.0 and <= SP."));
	if (!(p->HP >= p->SP && p->HP <= 1.f))
		return g_strdup(_("Error: HP must be >= SP and <= 1.0."));
	if (p->payne_colourstretchmodel == COL_SAT && !(p->do_red && p->do_green && p->do_blue))
		return g_strdup(_("Error: saturation stretch requires that all channels must be selected."));
	return NULL;
}

/* Op descriptors — GHS and AutoGHS are distinct logical ops that share
 * ght_single_image_hook (the mode lives in the user data). mem_ratio defaults
 * to 1.0; sites computing (COL_SAT ? 2.0 : 1.0) keep that per-site override. */
const op_descriptor op_desc_ghs = {
	.id = "stretch.ghs", .version = 1,
	.image_hook = ght_single_image_hook,
	.log_hook = ght_log_hook,
	.description = N_("Generalised Hyperbolic Stretch"),
	.mem_ratio = 1.0f,
	.flags = OP_MASK_CAPABLE | OP_ROI_CAPABLE,
	.serialize = ght_serialize, .deserialize = ght_deserialize,
	.check = ght_check,
};

const op_descriptor op_desc_autoghs = {
	.id = "stretch.autoghs", .version = 1,
	.image_hook = ght_single_image_hook,
	.log_hook = ght_log_hook,
	.description = N_("AutoGHS"),
	.mem_ratio = 1.0f,
	.flags = OP_MASK_CAPABLE,
	.serialize = ght_serialize, .deserialize = ght_deserialize,
	.check = ght_check,
};

// For clarity when referring to HSL layers
enum {
	HLAYER, SLAYER, LLAYER
};

int GHTsetup(ght_compute_params *c, float B, float D, float LP, float SP, float HP, int stretchtype) {
	if (D == 0.0f || stretchtype == STRETCH_LINEAR) {
		c->qlp = c->q0 = c->qwp = c->q1 = c->q = c->b1 = c->a2 = c->b2 = c->c2 = c->d2 = c->a3 = c->b3 = c->c3 = c->d3 = c->a4 = c->b4 = 0.0f;
		return 0;
	}
	else if (stretchtype == STRETCH_PAYNE_NORMAL) {
		if (B == -1.0f) {
			//B = -B;
			c->qlp = -1.0f*log1p(D*(SP - LP));
			c->q0 = c->qlp - D * LP / (1.0f + D * (SP - LP));
			c->qwp = log1p(D * (HP - SP));
			c->q1 = c->qwp + D * (1.0f - HP) / (1.0f + D * (HP - SP));
			c->q = 1.0f / (c->q1 - c->q0);
			c->b1 = D * c->q / (1.0f + D * (SP - LP));
			c->a2 = (-c->q0) * c->q;
			c->b2 = -c->q;
			c->c2 = 1.0f + D * SP;
			c->d2 = -D;
			c->a3 = (-c->q0) * c->q;
			c->b3 = c->q;
			c->c3 = 1.0f - D * SP;
			c->d3 = D;
			c->a4 = (c->qwp - c->q0 - D * HP / (1.0f + D * (HP - SP))) * c->q;
			c->b4 = c->q * D / (1.0f + D * (HP - SP));
		} else if (B < 0.0f) {
			B = -B;
			c->qlp = (1.0f - pow((1.0f + D * B * (SP - LP)), (B - 1.0f) / B)) / (B - 1.0f);
			c->q0 = c->qlp - D * LP * (pow((1.0f + D * B * (SP - LP)), -1.0f / B));
			c->qwp = (pow((1.0f + D * B * (HP - SP)), (B - 1.0f) / B) - 1.0f) / (B - 1.0f);
			c->q1 = c->qwp + D * (1.0f - HP) * (pow((1.0f + D * B * (HP - SP)), -1.0f / B));
			c->q = 1.0f / (c->q1 - c->q0);
			c->b1 = D * pow(1.0f + D * B * (SP - LP), -1.0f / B) *c->q;
			c->a2 = (1.0f/(B-1.0f)-c->q0) * c->q;
			c->b2 = -c->q/(B-1.0f);
			c->c2 = 1.0f + D * B * SP;
			c->d2 = -D * B;
			c->e2 = (B - 1.0f)/B;
			c->a3 = (-1.0f/(B-1.0f) - c->q0) *c->q;
			c->b3 = c->q/(B-1.0f);
			c->c3 = 1.0f - D * B * SP;
			c->d3 = D * B;
			c->e3 = (B - 1.0f) / B;
			c->a4 = (c->qwp - c->q0 - D * HP * pow((1.0f + D * B * (HP - SP)), -1.0f / B)) * c->q;
			c->b4 = D * pow((1.0f + D * B * (HP - SP)), -1.0f / B) * c->q;
		} else if (B == 0.0f) {
			c->qlp = exp(-D * (SP - LP));
			c->q0 = c->qlp - D * LP * exp(-D*(SP - LP));
			c->qwp = 2.0f - exp(-D * (HP -SP));
			c->q1 = c->qwp + D * (1.0f - HP) * exp (-D * (HP - SP));
			c->q = 1.0f / (c->q1 - c->q0);
			c->a1 = 0.0f;
			c->b1 = D * exp (-D * (SP - LP)) * c->q;
			c->a2 = -c->q0 * c->q;
			c->b2 = c->q;
			c->c2 = -D * SP;
			c->d2 = D;
			c->a3 = (2.0f - c->q0) * c->q;
			c->b3 = -c->q;
			c->c3 = D * SP;
			c->d3 = -D;
			c->a4 = (c->qwp - c->q0 - D * HP * exp(-D * (HP - SP))) * c->q;
			c->b4 = D * exp(-D * (HP - SP)) * c->q;
		} else if (B > 0.0f) {
			c->qlp = pow((1.0f + D * B * (SP - LP)), -1.0f/B);
			c->q0 = c->qlp - D * LP * pow((1 + D * B * (SP - LP)), -(1.0f + B) / B);
			c->qwp = 2.0f - pow(1.0f + D * B * (HP - SP), -1.0f / B);
			c->q1 = c->qwp + D * (1.0f - HP) * pow((1.0f + D * B * (HP - SP)), -(1.0f + B) / B);
			c->q = 1.0f / (c->q1 - c->q0);
			c->b1 = D * pow((1.0f + D * B * (SP - LP)), -(1.0f+B)/B) * c->q;
			c->a2 = -c->q0 * c->q;
			c->b2 = c->q;
			c->c2 = 1.0f + D * B * SP;
			c->d2 = -D * B;
			c->e2 = -1.0f / B;
			c->a3 = (2.0f - c->q0) * c->q;
			c->b3 = -c->q;
			c->c3 = 1.0f - D * B * SP;
			c->d3 = D * B;
			c->e3 = -1.0f / B;
			c->a4 = (c->qwp - c->q0 - D * HP * pow((1.0f + D * B * (HP - SP)), -(B + 1.0f) / B)) * c->q;
			c->b4 = (D * pow((1.0f + D * B * (HP - SP)), -(B + 1.0f) / B)) * c->q;
		}
	} else if (stretchtype == STRETCH_PAYNE_INVERSE) {
		if (B == -1.0f) {
			//B = -B;
			c->qlp = -1.0f * log1p(D * (SP - LP));
			c->q0 = c->qlp - D * LP / (1.0f + D * (SP - LP));
			c->qwp = log1p(D * (HP - SP));
			c->q1 = c->qwp + D * (1.0f - HP) / (1.0f + D * (HP - SP));
			c->q = 1.0f / (c->q1 - c->q0);
			c->LPT = (c->qlp-c->q0)*c->q;
			c->SPT = -c->q0*c->q;
			c->HPT = (c->qwp-c->q0)*c->q;
			c->b1 = (1.0f + D * (SP - LP)) / (D * c->q);
			c->a2 = (1.0f + D * SP) / D;
			c->b2 = -1.0f / D;
			c->c2 = - c->q0;
			c->d2 = - 1.0f/c->q;
			c->a3 = - (1.0f - D * SP) / D;
			c->b3 = 1.0f / D;
			c->c3 = c->q0;
			c->d3 = 1.0f / c->q;
			c->a4 = HP + (c->q0-c->qwp) * (1+D*(HP-SP))/D;
			c->b4 = (1.0f + D * (HP - SP) )/(c->q * D) ;
		} else if (B < 0.0f) {
			B = -B;
			c->qlp = (1.0f - pow((1.0f + D * B * (SP - LP)), (B - 1.0f) / B)) / (B - 1.0f);
			c->q0 = c->qlp - D * LP * (pow((1.0f + D * B * (SP - LP)), -1.0f / B));
			c->qwp = (pow((1.0f + D * B * (HP - SP)), (B - 1.0f) / B) - 1.0f) / (B - 1.0f);
			c->q1 = c->qwp + D * (1.0f - HP) * (pow((1.0f + D * B * (HP - SP)), -1.0f / B));
			c->q = 1.0f / (c->q1 - c->q0);
			c->LPT = (c->qlp-c->q0)*c->q;
			c->SPT = -c->q0*c->q;
			c->HPT = (c->qwp-c->q0)*c->q;
			c->b1 = pow(1.0f + D * B * (SP - LP), 1.0f / B) / (c->q * D);
			c->a2 = (1.0f + D * B * SP) / (D * B);
			c->b2 = -1.0f / (D * B);
			c->c2 = -c->q0*(B-1.0f) + 1.0f;
			c->d2 = (1.0f - B) / c->q;
			c->e2 = B / (B - 1.0f);
			c->a3 = (D * B * SP - 1.0f) / (D * B);
			c->b3 = 1.0f / (D * B);
			c->c3 = 1.0f + c->q0 * (B - 1);
			c->d3 = (B - 1.0f) / c->q;
			c->e3 = B / (B - 1.0f);
			c->a4 = (c->q0-c->qwp)/(D * pow((1.0f + D * B * (HP - SP)), -1.0f / B))+HP;
			c->b4 = 1.0f / (D * pow((1.0f + D * B * (HP - SP)), -1.0f / B) * c->q) ;
		} else if (B == 0.0f) {
			c->qlp = exp(-D * (SP - LP));
			c->q0 = c->qlp - D * LP * exp(-D*(SP - LP));
			c->qwp = 2.0f - exp(-D * (HP -SP));
			c->q1 = c->qwp + D * (1.0f - HP) * exp (-D * (HP - SP));
			c->q = 1.0f / (c->q1 - c->q0);
			c->LPT = (c->qlp-c->q0)*c->q;
			c->SPT = (1.0f-c->q0)*c->q;
			c->HPT = (c->qwp-c->q0)*c->q;
			c->a1 = 0.0f;
			c->b1 = 1.0f/(D * exp(-D * (SP - LP)) * c->q);
			c->a2 = SP;
			c->b2 = 1.0f / D;
			c->c2 = c->q0;
			c->d2 = 1.0f/c->q;
			c->a3 = SP;
			c->b3 = -1.0f / D;
			c->c3 = (2.0f - c->q0);
			c->d3 = -1.0f / c->q;
			c->a4 = (c->q0 - c->qwp)/(D * exp(-D * (HP - SP))) + HP;
			c->b4 = 1.0f/(D * exp(-D * (HP - SP)) * c->q);
		} else if (B > 0.0f) {
			c->qlp = pow(( 1.0f + D * B * (SP - LP)), -1.0f/B);
			c->q0 = c->qlp - D * LP * pow((1.0f + D * B * (SP - LP)), -(1.0f + B) / B);
			c->qwp = 2.0f - pow(1.0f + D * B * (HP - SP), -1.0f / B);
			c->q1 = c->qwp + D * (1.0f - HP) * pow((1.0f + D * B * (HP - SP)), -(1.0f + B) / B);
			c->q = 1.0f / (c->q1 - c->q0);
			c->LPT = (c->qlp-c->q0)*c->q;
			c->SPT = (1.0f-c->q0)*c->q;
			c->HPT = (c->qwp-c->q0)*c->q;
			c->b1 = 1/(D * pow((1.0f + D * B * (SP - LP)), -(1.0f + B) / B) * c->q);
			c->a2 = 1.0f / (D * B) + SP;
			c->b2 = -1.0f/(D * B);
			c->c2 = c->q0;
			c->d2 = 1.0f / c->q;
			c->e2 = -B;
			c->a3 = -1.0f / (D * B) + SP;
			c->b3 = 1.0f / (D * B);
			c->c3 = (2.0f - c->q0);
			c->d3 = -1.0f / c->q;
			c->e3 = -B;
			c->a4 = (c->q0-c->qwp)/(D * pow((1.0f + D * B * (HP - SP)), -(B + 1.0f) / B))+HP;
			c->b4 = 1.0f/((D * pow((1.0f + D * B * (HP - SP)), -(B + 1.0f) / B)) * c->q);
		}
	} else if (stretchtype == STRETCH_ASINH) {
		c->qlp = -log(D * (SP - LP) + pow((D * D * (SP - LP) * (SP - LP) + 1.0f), 0.5f));
		c->q0 = c->qlp - LP * D * pow((D * D * (SP - LP) * (SP - LP) + 1.0f), -0.5f);
		c->qwp = log(D * (HP - SP) + pow((D * D * (HP - SP) * (HP - SP) + 1.0f), 0.5f));
		c->q1 = c->qwp + (1.0f - HP) * D * pow((D * D * (HP - SP) * (HP - SP) +1.0f), -0.5f);
		c->q = 1.0f / (c->q1 - c->q0);
		c->a1 = 0.0f;
		c->b1 = D * pow((D * D * (SP - LP) * (SP - LP) + 1.0f),-0.5f)*c->q;
		c->a2 = -c->q0 * c->q;
		c->b2 = -c->q;
		c->c2 = -D;
		c->d2 = D * D;
		c->e2 = SP;
		c->a3 = -c->q0 * c->q;
		c->b3 = c->q;
		c->c3 = D;
		c->d3 = D * D;
		c->e3 = SP;
		c->a4 = (c->qwp - HP * D * pow((D * D * (HP - SP) * (HP - SP) + 1.0f), -0.5f) - c->q0) * c->q;
		c->b4 = D * pow((D * D * (HP - SP) * (HP - SP) + 1.0f), -0.5f) * c->q;
	}
	else if (stretchtype == STRETCH_INVASINH) {
		c->qlp = -log(D * (SP - LP) + pow((D * D * (SP - LP) * (SP - LP) + 1.0f), 0.5f));
		c->q0 = c->qlp - LP * D * pow((D * D * (SP - LP) * (SP - LP) + 1.0f), -0.5f);
		c->qwp = log(D * (HP - SP) + pow((D * D * (HP - SP) * (HP - SP) + 1.0f), 0.5f));
		c->q1 = c->qwp + (1.0f - HP) * D * pow((D * D * (HP - SP) * (HP - SP) +1.0f), -0.5f);
		c->q = 1.0f / (c->q1 - c->q0);
		c->a1 = 0.0f;
		c->b1 = D * pow((D * D * (SP - LP) * (SP - LP) + 1.0f),-0.5f)*c->q;
		c->a2 = -c->q0 * c->q;
		c->b2 = -c->q;
		c->c2 = -D;
		c->d2 = D * D;
		c->e2 = SP;
		c->a3 = -c->q0 * c->q;
		c->b3 = c->q;
		c->c3 = D;
		c->d3 = D * D;
		c->e3 = SP;
		c->a4 = (c->qwp - HP * D * pow((D * D * (HP - SP) * (HP - SP) + 1.0f), -0.5f) - c->q0) * c->q;
		c->b4 = D * pow((D * D * (HP - SP) * (HP - SP) + 1.0f), -0.5f) * c->q;
		c->LPT = c->a1 + c->b1 * LP;
		c->SPT = c->a2 + c->b2 * logf(c->c2 * (SP - c->e2) + sqrt(c->d2 * (SP - c->e2) * (SP - c->e2) + 1.0f));
		c->HPT = c->a4 + c->b4 * HP;
	}
	return 0;
}

/* Every stretch maps 0 to 0 and 1 to 1, but the formulas can round to a value
 * near them. So 0 always takes the lower linear part, where it is exact, by
 * the lower threshold being at least FLT_MIN. For the inverse stretch, whose
 * upper linear part is written as an interpolation, 1 takes it by the upper
 * threshold being below 1. */
#define GHT_MAX_HPT 0.99999994f

/* log(exp(L) + t) for t >= 0, without forming exp(L), which may be far below
 * the float range */
static double ght_log_exp_plus(double L, double t) {
	if (t <= 0.0)
		return L;
	const double lt = log(t), m = fmax(L, lt);
	return m + log1p(exp(fmin(L, lt) - m));
}

float GHT(float in, float B, float D, float LP, float SP, float HP, float BP, int stretchtype, const ght_compute_params *c) {
    float out;
    float ex, val, res1, res2;

    BP = (stretchtype == STRETCH_LINEAR) ? BP : 0.0f;

    if (stretchtype == STRETCH_PAYNE_NORMAL || stretchtype == STRETCH_PAYNE_INVERSE) {
        in = fmaxf(0.0f, (in - BP) / (1.0f - BP));

        if (D == 0.0f) {
            return in;
        }

        if (stretchtype == STRETCH_PAYNE_NORMAL) {
            if (B == -1.0f) {
                res1 = c->a2 + c->b2 * logf(c->c2 + c->d2 * in);
                res2 = c->a3 + c->b3 * logf(c->c3 + c->d3 * in);
            } else if (B < 0.0f || B > 0.0f) {
                res1 = c->a2 + c->b2 * powf(c->c2 + c->d2 * in, c->e2);
                res2 = c->a3 + c->b3 * powf(c->c3 + c->d3 * in, c->e3);
            } else {
                res1 = c->a2 + c->b2 * expf(c->c2 + c->d2 * in);
                res2 = c->a3 + c->b3 * expf(c->c3 + c->d3 * in);
            }
            out = (in < fmaxf(LP, FLT_MIN)) ? c->b1 * in : (in < SP) ? res1 : (in < HP) ? res2 : c->a4 + c->b4 * in;
        } else {
            if (B == -1.0f) {
                res1 = c->a2 + c->b2 * expf(c->c2 + c->d2 * in);
                res2 = c->a3 + c->b3 * expf(c->c3 + c->d3 * in);
            } else if (B < 0.0f || B > 0.0f) {
                res1 = c->a2 + c->b2 * powf(c->c2 + c->d2 * in, c->e2);
                res2 = c->a3 + c->b3 * powf(c->c3 + c->d3 * in, c->e3);
            } else {
                // See ght_eval_block()
                res1 = SP + ght_log_exp_plus(-D * (SP - LP), (in - c->LPT) / c->q) / D;
                res2 = SP - ght_log_exp_plus(-D * (HP - SP), (c->HPT - in) / c->q) / D;
            }
            // the linear parts as interpolations: their slopes can overflow
            const float HPT = fminf(c->HPT, GHT_MAX_HPT);
            out = (in < fmaxf(c->LPT, FLT_MIN)) ? in * LP / fmaxf(c->LPT, FLT_MIN) : (in < c->SPT) ? res1 : (in < HPT) ? res2 :
                HP + (1.0f - HP) * (in - HPT) / (1.0f - HPT);
        }
    } else if (stretchtype == STRETCH_LINEAR) {
        out = fmaxf(0.0f, (in - BP) / (1.0f - BP));
    } else if (stretchtype == STRETCH_ASINH) {
        in = fmaxf(0.0f, (in - BP) / (1.0f - BP));

        if (D == 0.0f) {
            out = in;
        } else {
            val = c->c2 * (in - c->e2) + sqrtf(c->d2 * (in - c->e2) * (in - c->e2) + 1.0f);
            res1 = c->a2 + c->b2 * logf(val);
            val = c->c3 * (in - c->e3) + sqrtf(c->d3 * (in - c->e3) * (in - c->e3) + 1.0f);
            res2 = c->a3 + c->b3 * logf(val);

            out = (in < fmaxf(LP, FLT_MIN)) ? c->a1 + c->b1 * in : (in < SP) ? res1 : (in < HP) ? res2 : c->a4 + c->b4 * in;
        }
    } else {
        if (D == 0.0f) {
            out = in;
        } else {
            ex = expf((c->a2 - in) / c->b2);
            res1 = c->e2 - (ex - (1.0f / ex)) / (2.0f * c->c2);
            ex = expf((c->a3 - in) / c->b3);
            res2 = c->e3 - (ex - (1.0f / ex)) / (2.0f * c->c3);

            out = (in < fmaxf(c->LPT, FLT_MIN)) ? (in - c->a1) / c->b1 : (in < c->SPT) ? res1 : (in < c->HPT) ? res2 : (in - c->a4) / c->b4;
        }
    }

    return out;
}

float GHTp(float in, const ght_params *params, const ght_compute_params *compute_params) {
	return GHT(in, params->B, params->D, params->LP, params->SP, params->HP, params->BP, params->stretchtype, compute_params);
}

/* Pixels are processed in blocks that fit in the L1 cache: a block is run
 * through simple loops that the compiler can vectorize, the choice between the
 * kinds of stretch being made once per block. */
#define GHT_BLOCK 1024

/* Evaluate the stretch on n values already clamped to [0, 1]. in and out may be
 * the same buffer. Same results as GHTp() within rounding.
 *
 * Between the two linear parts the stretch is the same function on either side
 * of SP with different coefficients, so these are selected first and the
 * expensive function is evaluated once. */
/* ght_log_exp_plus() in float, for vectorization, given Q = exp(L) in float,
 * which may be 0. Both terms are positive, so Q + t has no cancellation. Below
 * 1e-30, which only black or nearly black pixels reach, the logarithm comes
 * from the exponent of t, within log(2). */
static inline float ght_log_exp_plusf(float L, float Q, float t) {
	const float sum = Q + t;
	const float large = fast_logf(fast_maxf(sum, 1e-30f));
	/* t * 2^64 is normal */
	const float exponent = (float) ((fast_float_to_bits(t * 18446744073709551616.f) >> 23) - 127 - 64);
	const float small = t > 0.f ? fast_maxf(L, exponent * 0.693147181f) : L;
	return sum >= 1e-30f ? large : small;
}

/* x^-n for 0 < n < 32, by squaring: much cheaper than fast_powf(). n is the
 * same for all pixels, so the tests on it don't depend on the data. */
static inline float ght_powi_inv(float x, int n) {
	float p = x, r = (n & 1) ? x : 1.f;
	p *= p; r = (n & 2) ? r * p : r;
	p *= p; r = (n & 4) ? r * p : r;
	p *= p; r = (n & 8) ? r * p : r;
	p *= p; r = (n & 16) ? r * p : r;
	return 1.f / r;
}

static void ght_eval_block(const float *in, float *out, int n, const ght_params *params, const ght_compute_params *c) {
	const int type = params->stretchtype;
	const gboolean inverse = type == STRETCH_PAYNE_INVERSE || type == STRETCH_INVASINH;
	const float T1 = fast_maxf(inverse ? c->LPT : params->LP, FLT_MIN);
	const float T2 = inverse ? c->SPT : params->SP;
	const float T3 = type == STRETCH_PAYNE_INVERSE ? fast_minf(c->HPT, GHT_MAX_HPT) : inverse ? c->HPT : params->HP;
	const float B = params->B;
	const float a1 = c->a1, b1 = c->b1, a4 = c->a4, b4 = c->b4;
	const float a2 = c->a2, b2 = c->b2, c2 = c->c2, d2 = c->d2, e2 = c->e2;
	const float a3 = c->a3, b3 = c->b3, c3 = c->c3, d3 = c->d3;

	/* Blocks entirely in one of the linear parts, such as dark background
	 * below LP, only need that part. */
	int nlow = 0, nhigh = 0;
#pragma omp simd reduction(+:nlow, nhigh)
	for (int i = 0; i < n; i++) {
		nlow += in[i] < T1;
		nhigh += in[i] >= T3;
	}

#define GHT_LOOP(low_part, middle_part, high_part) \
	if (nlow == n) { \
		_Pragma("omp simd") \
		for (int i = 0; i < n; i++) { \
			const float x = in[i]; \
			out[i] = low_part; \
		} \
	} else if (nhigh == n) { \
		_Pragma("omp simd") \
		for (int i = 0; i < n; i++) { \
			const float x = in[i]; \
			out[i] = high_part; \
		} \
	} else { \
		_Pragma("omp simd") \
		for (int i = 0; i < n; i++) { \
			const float x = in[i]; \
			const float a = x < T2 ? a2 : a3, b = x < T2 ? b2 : b3; \
			const float cc = x < T2 ? c2 : c3, d = x < T2 ? d2 : d3; \
			(void) a; (void) b; (void) cc; (void) d; \
			const float low = low_part, middle = middle_part, high = high_part; \
			float y = x < T3 ? middle : high; \
			y = x < T1 ? low : y; \
			out[i] = y; \
		} \
	}

	if (type == STRETCH_LINEAR) {
		const float invscale = 1.0f / (1.0f - params->BP);
		const float offset = params->BP * invscale;
#pragma omp simd
		for (int i = 0; i < n; i++)
			out[i] = fast_maxf(in[i] * invscale - offset, 0.f);
	} else if (type == STRETCH_ASINH) {
		/* d2 == d3 and e2 == e3 */
		GHT_LOOP(a1 + b1 * x,
		         a + b * fast_logf(cc * (x - e2) + sqrtf(d * (x - e2) * (x - e2) + 1.0f)),
		         a4 + b4 * x)
	} else if (type == STRETCH_INVASINH) {
		const float inv_b1 = 1.f / b1, inv_b4 = 1.f / b4;
		GHT_LOOP((x - a1) * inv_b1,
		         ({ const float ex = fast_expf((a - x) / b); e2 - (ex - 1.0f / ex) / (2.0f * cc); }),
		         (x - a4) * inv_b4)
	} else if (type == STRETCH_PAYNE_INVERSE && B != 0.0f) {
		/* The linear parts are written as interpolations: for large D, the
		 * slope of the upper one overflows. */
		const float LP = params->LP, HP = params->HP;
		const float inv_1mT3 = 1.f / (1.f - T3), LP_T1 = LP / T1;
		if (B == -1.0f) {
			GHT_LOOP(x * LP_T1, a + b * fast_expf(cc + d * x), HP + (1.f - HP) * (x - T3) * inv_1mT3)
		} else if (B > 0.f && B < 32.f && B == (float) (int) B) {
			/* the exponent e2 is -B */
			const int nB = (int) B;
			GHT_LOOP(x * LP_T1, a + b * ght_powi_inv(cc + d * x, nB), HP + (1.f - HP) * (x - T3) * inv_1mT3)
		} else {
			GHT_LOOP(x * LP_T1, a + b * fast_powf(cc + d * x, e2), HP + (1.f - HP) * (x - T3) * inv_1mT3)
		}
	} else if (B != 0.0f && B != -1.0f) {
		/* e2 == e3 */
		GHT_LOOP(b1 * x, a + b * fast_powf(cc + d * x, e2), a4 + b4 * x)
	} else if (B == -1.0f && type == STRETCH_PAYNE_NORMAL) {
		GHT_LOOP(b1 * x, a + b * fast_logf(cc + d * x), a4 + b4 * x)
	} else if (B == 0.0f && type == STRETCH_PAYNE_INVERSE) {
		/* The arguments of the logarithms, q0 + x / q and 2 - q0 - x / q, go
		 * down to exp(-D (SP - LP)) at LPT and exp(-D (HP - SP)) at HPT, far
		 * below the float range for large D. So they are written as these
		 * values plus the distance to LPT or HPT, and added in logarithms.
		 * The linear parts are written as interpolations, as their slopes
		 * overflow too. */
		const float LP = params->LP, SP = params->SP, HP = params->HP, D = params->D;
		const float L1 = -D * (SP - LP), L3 = -D * (HP - SP), invq = 1.f / c->q, invD = 1.f / D;
		const float Q1 = (float) exp(L1), Q3 = (float) exp(L3);
		const float LPT = c->LPT, HPT = c->HPT, inv_1mT3 = 1.f / (1.f - T3), LP_T1 = LP / T1;
		GHT_LOOP(x * LP_T1,
		         SP + (x < T2 ? invD : -invD) *
		              ght_log_exp_plusf(x < T2 ? L1 : L3, x < T2 ? Q1 : Q3, (x < T2 ? x - LPT : HPT - x) * invq),
		         HP + (1.f - HP) * (x - T3) * inv_1mT3)
	} else if (B == 0.0f || B == -1.0f) {
		GHT_LOOP(b1 * x, a + b * fast_expf(cc + d * x), a4 + b4 * x)
	}
#undef GHT_LOOP
}

static void clamp01_block(const float *in, float *out, int n) {
#pragma omp simd
	for (int i = 0; i < n; i++)
		out[i] = clamp01f(in[i]);
}

/* m: largest stretched value of the selected channels. The others are left
 * as they are, so they must not limit the stretch. */
static void stretched_max_block(float f[3][GHT_BLOCK], const float *k, const gboolean *do_channel, float *m, int n) {
	const float w0 = do_channel[0] ? 1.f : 0.f, w1 = do_channel[1] ? 1.f : 0.f, w2 = do_channel[2] ? 1.f : 0.f;
#pragma omp simd
	for (int i = 0; i < n; i++)
		m[i] = fast_maxf(w0 * f[0][i], fast_maxf(w1 * f[1][i], w2 * f[2][i])) * k[i];
}

static float max_block(const float *m, int n) {
	float max = 0.f;
	for (int i = 0; i < n; i++)
		max = fast_maxf(m[i], max);
	return max;
}

void apply_linked_ght_to_fbuf_lum(float* fbuf, float* out, size_t layersize, size_t nchans, ght_params *params, gboolean multithreaded) {
	const clip_mode_t clip_mode = params->clip_mode;
	const gboolean do_channel[3] = { params->do_red, params->do_green, params->do_blue };
	int active_channels = 3;
	const float m_CB = 1.f;
	float* fpbuf[nchans];
	float* outp[nchans];
	for (size_t chan = 0; chan < nchans; chan++) {
		size_t ndata = chan * layersize;
		fpbuf[chan] = fbuf + ndata;
		outp[chan] = out + ndata;
		if (!do_channel[chan])
			active_channels--;
	}
	if (active_channels == 0) {
		siril_log_error(_("Error: no channels selected. Doing nothing.\n"));
		return;
	}
	struct ght_compute_params compute_params = { 0 };
	// If only working with selected channels, human-weighted luminance no longer
	// makes sense so luminance-based stretches are forced to even weighting.
	const float invchans = 1.f / active_channels;
	if (!(do_channel[0] && do_channel[1] && do_channel[2]))
		if (params->payne_colourstretchmodel == COL_HUMANLUM)
			params->payne_colourstretchmodel = COL_EVENLUM;
	const gboolean even = params->payne_colourstretchmodel == COL_EVENLUM;
	const float factor_red   = do_channel[0] ? (even ? invchans : 0.2126f) : 0.f;
	const float factor_green = do_channel[1] ? (even ? invchans : 0.7152f) : 0.f;
	const float factor_blue  = do_channel[2] ? (even ? invchans : 0.0722f) : 0.f;
	GHTsetup(&compute_params, params->B, params->D, params->LP, params->SP, params->HP, params->stretchtype);

	// D == 0 for non-linear stretches: identity (just clamp to [0,1]).
	// GHTsetup zeros all compute params when D==0, which would collapse the
	// image to black.
	const gboolean identity = params->D == 0.f && params->stretchtype != STRETCH_LINEAR;

	// The global rescaling needs a first pass to find the maximum
	const int passes = (clip_mode == RESCALEGLOBAL && !identity) ? 2 : 1;
	float globalmax = -FLT_MAX;
	float inv_globalmax = 1.f;

	for (int pass = 0; pass < passes; pass++) {
		const gboolean find_max = passes == 2 && pass == 0;
#ifdef _OPENMP
#pragma omp parallel for num_threads(com.max_thread) schedule(static) reduction(max:globalmax) if (multithreaded)
#endif
		for (size_t start = 0; start < layersize; start += GHT_BLOCK) {
			const int n = (int) min((size_t) GHT_BLOCK, layersize - start);
			float f[3][GHT_BLOCK], fbar[GHT_BLOCK], k[GHT_BLOCK];
			for (int chan = 0; chan < 3; chan++) {
				const float *src = fpbuf[chan] + start;
				if (passes == 2 && pass == 1) {
					// the maximum is already accounted for by inv_globalmax
#pragma omp simd
					for (int i = 0; i < n; i++)
						f[chan][i] = fast_maxf(src[i], 0.f);
				} else {
					clamp01_block(src, f[chan], n);
				}
			}
			if (identity) {
				for (int chan = 0; chan < 3; chan++)
					memcpy(outp[chan] + start, f[chan], n * sizeof(float));
				continue;
			}

			// k: stretch factor of the luminance
#pragma omp simd
			for (int i = 0; i < n; i++)
				fbar[i] = factor_red * f[0][i] + factor_green * f[1][i] + factor_blue * f[2][i];
			ght_eval_block(fbar, k, n, params, &compute_params);
			/* black stays black, whatever the rounding of the stretch at 0 */
#pragma omp simd
			for (int i = 0; i < n; i++) {
				const float gain = k[i] / fast_maxf(fbar[i], FLT_MIN);
				k[i] = fbar[i] > 0.f ? gain : 0.f;
			}

			if (find_max) {
				stretched_max_block(f, k, do_channel, fbar, n);
				globalmax = fast_maxf(max_block(fbar, n), globalmax);
				continue;
			}

			clip_mode_t mode = clip_mode;
			if (mode == RGBBLEND) {
				/* the blend only changes pixels with a stretched channel
				 * above 1: without any, it is the same as clipping */
				stretched_max_block(f, k, do_channel, fbar, n);
				if (max_block(fbar, n) <= 1.f)
					mode = CLIP;
			}

			switch (mode) {
			case CLIP:
				for (int chan = 0; chan < 3; chan++) {
					if (!do_channel[chan]) continue;
#pragma omp simd
					for (int i = 0; i < n; i++)
						f[chan][i] = clamp01f(f[chan][i] * k[i]);
				}
				break;

			case RGBBLEND: {
				const float w[3] = { do_channel[0] ? 1.f : 0.f, do_channel[1] ? 1.f : 0.f, do_channel[2] ? 1.f : 0.f };
				float tf[3][GHT_BLOCK];
				for (int chan = 0; chan < 3; chan++) {
					if (do_channel[chan])
						ght_eval_block(f[chan], tf[chan], n, params, &compute_params);
					else
						memset(tf[chan], 0, n * sizeof(float));
				}
#pragma omp simd
				for (int i = 0; i < n; i++) {
					const blend_data data = {
						.sf = { w[0] * f[0][i] * k[i], w[1] * f[1][i] * k[i], w[2] * f[2][i] * k[i] },
						.tf = { tf[0][i], tf[1][i], tf[2][i] },
						.do_channel = do_channel
					};
					rgbblend(&data, &f[0][i], &f[1][i], &f[2][i], m_CB);
				}
				break;
			}

			case RESCALE:
				stretched_max_block(f, k, do_channel, fbar, n);
#pragma omp simd
				for (int i = 0; i < n; i++)
					k[i] = fbar[i] > 1.f ? k[i] / fbar[i] : k[i];
				for (int chan = 0; chan < 3; chan++) {
					if (!do_channel[chan]) continue;
#pragma omp simd
					for (int i = 0; i < n; i++)
						f[chan][i] *= k[i];
				}
				break;

			case RESCALEGLOBAL:
				for (int chan = 0; chan < 3; chan++) {
					if (!do_channel[chan]) continue;
#pragma omp simd
					for (int i = 0; i < n; i++)
						f[chan][i] *= k[i] * inv_globalmax;
				}
				break;
			}
			for (int chan = 0; chan < 3; chan++)
				memcpy(outp[chan] + start, f[chan], n * sizeof(float));
		}
		if (find_max && globalmax > 0.f)
			inv_globalmax = 1.f / globalmax;
	}
}

void apply_linked_ght_to_fbuf_indep(float* in, float* out, size_t layersize, size_t nchans, ght_params *params, gboolean multithreaded) {
	const gboolean do_channel[3] = { params->do_red, params->do_green, params->do_blue };
	int active_channels = 3;
	for (size_t chan = 0; chan < nchans; chan++) {
		if (!do_channel[chan])
			active_channels--;
	}
	if (active_channels == 0) {
		siril_log_error(_("Error: no channels selected. Doing nothing.\n"));
		return;
	}
	struct ght_compute_params compute_params = { 0 };
	GHTsetup(&compute_params, params->B, params->D, params->LP, params->SP, params->HP, params->stretchtype);

	// D == 0 for non-linear stretches: identity (just clamp to [0,1]).
	const gboolean identity = params->D == 0.f && params->stretchtype != STRETCH_LINEAR;

	for (size_t chan = 0; chan < nchans; chan++) {
		const float *src = in + chan * layersize;
		float *dst = out + chan * layersize;
		const gboolean stretch = do_channel[chan] && !identity;
#ifdef _OPENMP
#pragma omp parallel for num_threads(com.max_thread) schedule(static) if (multithreaded)
#endif
		for (size_t start = 0; start < layersize; start += GHT_BLOCK) {
			const int n = (int) min((size_t) GHT_BLOCK, layersize - start);
			clamp01_block(src + start, dst + start, n);
			if (stretch)
				ght_eval_block(dst + start, dst + start, n, params, &compute_params);
		}
	}
}

void apply_linked_ght_to_Wbuf_lum(WORD* buf, WORD* out, size_t layersize, size_t nchans, ght_params *params, gboolean multithreaded) {
	const clip_mode_t clip_mode = params->clip_mode;
	const gboolean do_channel[3] = { params->do_red, params->do_green, params->do_blue };
	const float invnorm = 1.0f / USHRT_MAX_SINGLE;
	int active_channels = 3;
	float m_CB = 1.f; // This could be set to 0.f to switch off RGBBlend
	WORD* Wpbuf[nchans];
	WORD* outp[nchans];
	for (size_t chan = 0; chan < nchans; chan++) {
		size_t ndata = chan * layersize;
		Wpbuf[chan] = buf + ndata;
		outp[chan] = out + ndata;
		if (!do_channel[chan])
			active_channels--;
	}
	if (active_channels == 0) {
		siril_log_error(_("Error: no channels selected. Doing nothing.\n"));
		return;
	}
	struct ght_compute_params compute_params = { 0 };
	// Independent stretching of mono or RGB channels
	// If only working with selected channels, human-weighted luminance no longer makes sense so luminance
	// based stretches are forced to even weighting
	if (!(do_channel[0] && do_channel[1] && do_channel[2]))
		if (params->payne_colourstretchmodel == COL_HUMANLUM)
			params->payne_colourstretchmodel = COL_EVENLUM;
	float factor_red = params->payne_colourstretchmodel == COL_EVENLUM ? 1.f / active_channels : 0.2126f;
	float factor_green = params->payne_colourstretchmodel == COL_EVENLUM ? 1.f / active_channels : 0.7152f;
	float factor_blue = params->payne_colourstretchmodel == COL_EVENLUM ? 1.f / active_channels : 0.0722f;
	// Do calcs that can be done prior to the loop
	GHTsetup(&compute_params, params->B, params->D, params->LP, params->SP, params->HP, params->stretchtype);
	float globalmax = -FLT_MAX;
	const float weight[3] = { do_channel[0] ? invnorm : 0.f, do_channel[1] ? invnorm : 0.f, do_channel[2] ? invnorm : 0.f };

	// Set up a LUT
	WORD *lut = malloc((USHRT_MAX + 1) * sizeof(WORD));
#ifdef _OPENMP
	// This is only a small loop: 8 threads seems to be about as many as is worthwhile
	// because of the thread startup cost
	int threads = min(com.max_thread, 8);
#pragma omp parallel for num_threads(threads) schedule(static) if (multithreaded)
#endif
	for (int i = 0 ; i <= USHRT_MAX ; i++) {
		lut[i] = roundf_to_WORD(USHRT_MAX_SINGLE * GHTp(i * invnorm, params, &compute_params));
	}

	// Loop over pixels
#ifdef _OPENMP
#pragma omp parallel for num_threads(com.max_thread) schedule(static) reduction(max:globalmax) if (multithreaded)
#endif
	for (size_t i = 0 ; i < layersize ; i++) {
		// the channels left alone are 0 here, so that they don't limit the
		// stretch of the others
		float f[3];
		if (clip_mode == RGBBLEND) {
			for (size_t chan = 0; chan < 3 ; chan++)
				f[chan] = clamp01f(Wpbuf[chan][i] * weight[chan]);
		} else {
			for (size_t chan = 0; chan < 3 ; chan++)
				f[chan] = Wpbuf[chan][i] * weight[chan];
		}
		WORD fbar = roundf_to_WORD(USHRT_MAX_SINGLE * (do_channel[0] * factor_red * f[0] + do_channel[1] * factor_green * f[1] + do_channel[2] * factor_blue * f[2]));
		WORD sfbar = lut[fbar];
		float stretch_factor = (fbar == 0) ? 0.f : (float) sfbar / (float) fbar;
		blend_data data = { .do_channel = do_channel };
		//Calculate the luminance and independent channel stretches for the pixel
		for (size_t chan = 0; chan < 3 ; chan++) {
			data.sf[chan] = f[chan] * stretch_factor;
		}

		if (clip_mode == RGBBLEND) {
			for (size_t chan = 0; chan < 3 ; chan++) {
				if (do_channel[chan]) {
					data.tf[chan] = invnorm * lut[roundf_to_WORD(USHRT_MAX_SINGLE * f[chan])];
				}
			}
		}
		float maxval;
		switch (clip_mode) {
			case CLIP:
				for (size_t chan = 0 ; chan < 3 ; chan++) {
					outp[chan][i] = (do_channel[chan]) ? roundf_to_WORD(USHRT_MAX_SINGLE * data.sf[chan]) : Wpbuf[chan][i];
				}
				break;
			case RGBBLEND:
				rgbblend(&data, &data.sf[0], &data.sf[1], &data.sf[2], m_CB);
				for (size_t chan = 0 ; chan < 3 ; chan++) {
					outp[chan][i] = (do_channel[chan]) ? roundf_to_WORD(USHRT_MAX_SINGLE * data.sf[chan]) : Wpbuf[chan][i];
				}
				break;
			case RESCALE:
				maxval = fast_maxf(data.sf[0], fast_maxf(data.sf[1], data.sf[2]));
				float invmaxval = 1.f / maxval;
				if (maxval > 1.f) {
					data.sf[0] *= invmaxval;
					data.sf[1] *= invmaxval;
					data.sf[2] *= invmaxval;
				}
				for (size_t chan = 0 ; chan < 3 ; chan++) {
					outp[chan][i] = (do_channel[chan]) ? roundf_to_WORD(USHRT_MAX_SINGLE * data.sf[chan]) : Wpbuf[chan][i];
				}
				break;
			case RESCALEGLOBAL:
				maxval = fast_maxf(data.sf[0], fast_maxf(data.sf[1], data.sf[2]));
				if (maxval > globalmax)
					globalmax = maxval;
				break;
		}
	}
	free(lut);
	if (clip_mode == RESCALEGLOBAL) {
#ifdef _OPENMP
#pragma omp parallel for num_threads(com.max_thread) schedule(static) if (multithreaded)
#endif
		for (size_t i = 0 ; i < layersize ; i++) {
			float f[3];
			for (size_t chan = 0; chan < 3 ; chan++)
				f[chan] = Wpbuf[chan][i] * invnorm;
			float fbar = (int) do_channel[0] * factor_red * f[0] + (int) do_channel[1] * factor_green * f[1] + (int) do_channel[2] * factor_blue * f[2];
			float sfbar = GHTp(fbar, params, &compute_params);
			float stretch_factor = (fbar == 0) ? 0.f : sfbar / fbar;
			blend_data data = { .do_channel = do_channel };
			//Calculate the luminance and independent channel stretches for the pixel
			for (size_t chan = 0; chan < 3 ; chan++) {
				data.sf[chan] = f[chan] * stretch_factor;
			}
			for (size_t chan = 0 ; chan < 3 ; chan++) {
				data.sf[chan] /= globalmax;
				outp[chan][i] = (do_channel[chan]) ? roundf_to_WORD(USHRT_MAX_SINGLE * data.sf[chan]) : Wpbuf[chan][i];
			}
		}
	}
}

void apply_linked_ght_to_Wbuf_indep(WORD* in, WORD* out, size_t layersize, size_t nchans, ght_params *params, gboolean multithreaded) {
	const gboolean do_channel[3] = { params->do_red, params->do_green, params->do_blue };
	const float invnorm = 1.0f / USHRT_MAX_SINGLE;
	int active_channels = 3;
	WORD *Wpbuf[nchans], *Wpout[nchans];
	for (size_t chan = 0; chan < nchans; chan++) {
		size_t ndata = chan * layersize;
		Wpbuf[chan] = in + ndata;
		Wpout[chan] = out + ndata;
		if (!do_channel[chan])
			active_channels--;
	}
	if (active_channels == 0) {
		siril_log_error(_("Error: no channels selected. Doing nothing.\n"));
		return;
	}
	struct ght_compute_params compute_params;

	// Do calcs that can be done prior to the loop
	GHTsetup(&compute_params, params->B, params->D, params->LP, params->SP, params->HP, params->stretchtype);

	// Set up a LUT
	WORD *lut = malloc((USHRT_MAX + 1) * sizeof(WORD));
#ifdef _OPENMP
	// This is only a small loop: 8 threads seems to be about as many as is worthwhile
	// because of the thread startup cost
	int threads = min(com.max_thread, 8);
#pragma omp parallel for num_threads(threads) schedule(static) if (multithreaded)
#endif
	for (int i = 0 ; i <= USHRT_MAX ; i++) {
		lut[i] = roundf_to_WORD(USHRT_MAX_SINGLE * GHTp(i * invnorm, params, &compute_params));
	}

	// Loop over pixels: independent stretching of mono or RGB channels
#ifdef _OPENMP
#pragma omp parallel for num_threads(com.max_thread) schedule(static) collapse(2) if (multithreaded)
#endif
	for (size_t chan=0; chan < nchans; chan++) {
		for (size_t i = 0; i < layersize; i++) {
			Wpout[chan][i] = do_channel[chan] ? lut[Wpbuf[chan][i]] : Wpbuf[chan][i];
		}
	}
	free(lut);
}

void apply_linked_ght_to_fits(fits *from, fits *to, ght_params *params, gboolean multithreaded) {
	g_assert(from);
	g_assert(from->naxes[2] == 1 || from->naxes[2] == 3);
	g_assert(from->type == to->type);
	size_t npixels = from->rx * from->ry;
	if (from->type == DATA_FLOAT) {
		if (from->naxes[2] == 3 && params->stretchtype != STRETCH_LINEAR && params->payne_colourstretchmodel != COL_INDEP) {
			apply_linked_ght_to_fbuf_lum(from->fdata, to->fdata, npixels, from->naxes[2], params, multithreaded);
		} else {
			apply_linked_ght_to_fbuf_indep(from->fdata, to->fdata, npixels, from->naxes[2], params, multithreaded);
		}
	} else if (from->type == DATA_USHORT) {
		if (from->naxes[2] == 3 && params->stretchtype != STRETCH_LINEAR && params->payne_colourstretchmodel != COL_INDEP) {
			apply_linked_ght_to_Wbuf_lum(from->data, to->data, npixels, from->naxes[2], params, multithreaded);
		} else {
			apply_linked_ght_to_Wbuf_indep(from->data, to->data, npixels, from->naxes[2], params, multithreaded);
		}
	}
	invalidate_stats_from_fit(to);
	return;
}

void apply_ght_to_fits_channel(fits *from, fits *to, int channel, ght_params *params, gboolean multithreaded) {
	g_assert(from);
	g_assert(from->naxes[2] <= 3 && from->naxes[2] > channel);
	g_assert(from->type == to->type);
	size_t npixels = from->rx * from->ry;
	if (from->type == DATA_FLOAT) {
		apply_linked_ght_to_fbuf_indep(from->fpdata[channel], to->fpdata[channel], npixels, 1, params, multithreaded);
	} else if (from->type == DATA_USHORT) {
		apply_linked_ght_to_Wbuf_indep(from->pdata[channel], to->pdata[channel], npixels, 1, params, multithreaded);
	}
	invalidate_stats_from_fit(to);
	return;
}

/* Can't avoid creation of a full-sized float buffer here owing to the need to convert to hsl and back */
void apply_sat_ght_to_fits(fits *fit, ght_params *params, gboolean multithreaded) {
	g_assert(fit);
	g_assert(fit->naxes[2] == 1 || fit->naxes[2] == 3);
	if (fit->naxes[2] == 1)
		return;
	size_t npixels = fit->rx * fit->ry;

	if (fit->type == DATA_FLOAT) {
#ifdef _OPENMP
#pragma omp parallel for num_threads(com.max_thread) schedule(static) if (multithreaded)
#endif
		for (long i = 0; i < npixels; i++) {
			rgb_to_hslf(fit->fpdata[RLAYER][i], fit->fpdata[GLAYER][i], fit->fpdata[BLAYER][i], &fit->fpdata[HLAYER][i], &fit->fpdata[SLAYER][i], &fit->fpdata[LLAYER][i]);
		}

		apply_linked_ght_to_fbuf_indep(fit->fpdata[SLAYER], fit->fpdata[SLAYER], npixels, 1, params, multithreaded);

#ifdef _OPENMP
#pragma omp parallel for num_threads(com.max_thread) schedule(static) if (multithreaded)
#endif
		for (long i = 0; i < npixels; i++) {
			hsl_to_rgbf(fit->fpdata[HLAYER][i], fit->fpdata[SLAYER][i], fit->fpdata[LLAYER][i], &fit->fpdata[RLAYER][i], &fit->fpdata[GLAYER][i], &fit->fpdata[BLAYER][i]);
		}
	} else if (fit->type == DATA_USHORT) {

#ifdef _OPENMP
#pragma omp parallel for num_threads(com.max_thread) schedule(static) if (multithreaded)
#endif
		for (long i = 0; i < npixels; i++) {
			rgbw_to_hslw(fit->pdata[RLAYER][i], fit->pdata[GLAYER][i], fit->pdata[BLAYER][i], &fit->pdata[HLAYER][i], &fit->pdata[SLAYER][i], &fit->pdata[LLAYER][i]);
		}

		apply_linked_ght_to_Wbuf_indep(fit->pdata[SLAYER], fit->pdata[SLAYER], npixels, 1, params, multithreaded);

#ifdef _OPENMP
#pragma omp parallel for num_threads(com.max_thread) schedule(static) if (multithreaded)
#endif
		for (long i = 0; i < npixels; i++) {
			hslw_to_rgbw(fit->pdata[HLAYER][i], fit->pdata[SLAYER][i], fit->pdata[LLAYER][i], &fit->pdata[RLAYER][i], &fit->pdata[GLAYER][i], &fit->pdata[BLAYER][i]);
		}
	}
	invalidate_stats_from_fit(fit);
	return;
}

/* ── GHT data lifecycle (moved from gui/histogram.c) ───────────────────── */

struct ght_data *create_ght_data(void) {
	struct ght_data *data = calloc(1, sizeof(struct ght_data));
	if (!data) {
		PRINT_ALLOC_ERR;
		return NULL;
	}
	data->destroy_fn = destroy_ght_data;
	return data;
}

void destroy_ght_data(void *args) {
	if (!args) return;
	struct ght_data *data = (struct ght_data *)args;
	free(data->seqEntry);
	free(data->params_ght);
	free(data);
}

/* ── GHT processing hooks (moved from gui/histogram.c) ─────────────────── */

gchar *generate_ght_log_message(const ght_params *params) {
	gchar *log_string = NULL;
	gboolean sat = (params->payne_colourstretchmodel == COL_SAT);

	switch (params->stretchtype) {
	case STRETCH_PAYNE_NORMAL:
		log_string = g_strdup_printf(
			sat ? _("GHS SAT pivot: %.6f, amount: %.6f, local: %.6f [%.6f %.6f]")
			    : _("GHS pivot: %.6f, amount: %.6f, local: %.6f [%.6f %.6f]"),
			params->SP, params->D, params->B, params->LP, params->HP);
		break;
	case STRETCH_PAYNE_INVERSE:
		log_string = g_strdup_printf(
			sat ? _("GHS INV SAT pivot: %.6f, amount: %.6f, local: %.6f [%.6f %.6f]")
			    : _("GHS INV pivot: %.6f, amount: %.6f, local: %.6f [%.6f %.6f]"),
			params->SP, params->D, params->B, params->LP, params->HP);
		break;
	case STRETCH_ASINH:
		log_string = g_strdup_printf(
			sat ? _("GHS ASINH SAT pivot: %.6f, amount: %.6f [%.6f %.6f]")
			    : _("GHS ASINH pivot: %.6f, amount: %.6f [%.6f %.6f]"),
			params->SP, params->D, params->LP, params->HP);
		break;
	case STRETCH_INVASINH:
		log_string = g_strdup_printf(
			sat ? _("GHS ASINH INV SAT pivot: %.6f, amount: %.6f [%.6f %.6f]")
			    : _("GHS ASINH INV pivot: %.6f, amount: %.6f [%.6f %.6f]"),
			params->SP, params->D, params->LP, params->HP);
		break;
	default:
		log_string = g_strdup_printf(_("GHS LINEAR: BP shift (new BP: %.6f)"), params->BP);
		break;
	}
	return log_string;
}

gchar *ght_log_hook(gpointer p, log_hook_detail detail) {
	(void)detail;
	struct ght_data *args = (struct ght_data *)p;
	return generate_ght_log_message(args->params_ght);
}

float autoghs_limit_SP(float SP, float lp, float hp) {
	if (SP >= lp && SP <= hp)
		return SP;
	siril_log_warning(_("Symmetry point %f is out of the limits, using the nearest one\n"), SP);
	return SP >= lp ? hp : lp;	// also for NaN
}

gboolean autoghs_linked_SP(fits *fit, float shadows_clipping, float lp, float hp, float *SP) {
	const int nb_channels = (int)fit->naxes[2];
	imstats *stats[3] = { NULL };
	const int ret = compute_all_channels_statistics_single_image(fit, STATS_BASIC, MULTI_THREADED, stats);
	double median = 0.0, sigma = 0.0;
	for (int i = 0; i < nb_channels; ++i) {
		if (!ret) {
			median += stats[i]->median;
			sigma += stats[i]->sigma;
		}
		free_stats(stats[i]);
	}
	if (ret)
		return FALSE;
	median /= nb_channels;
	sigma /= nb_channels;
	*SP = median + shadows_clipping * sigma;
	if (fit->type == DATA_USHORT)
		*SP *= (fit->orig_bitpix == BYTE_IMG) ? INV_UCHAR_MAX_SINGLE : INV_USHRT_MAX_SINGLE;
	*SP = autoghs_limit_SP(*SP, lp, hp);
	siril_log_message(_("Symmetry point SP=%f\n"), *SP);
	return TRUE;
}

int ght_single_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	(void)threads;
	struct ght_data *data = (struct ght_data *)args->user;
	if (!data || !data->params_ght) return 1;
	ght_params *p = data->params_ght;
	if (data->automatic && args->nde_replay) {
		invalidate_stats_from_fit(fit);
		if (!autoghs_linked_SP(fit, data->shadows_clipping, p->LP, p->HP, &p->SP))
			return 1;
	}
	if (data->params_ght->payne_colourstretchmodel == COL_SAT)
		apply_sat_ght_to_fits(fit, data->params_ght, TRUE);
	else
		apply_linked_ght_to_fits(fit, fit, data->params_ght, TRUE);
	if (data->auto_display_compensation)
		gui_iface.apply_display_icc_compensation((gpointer)fit);
	return 0;
}

static int ght_image_hook(struct generic_seq_args *args, int o, int i, fits *fit,
		rectangle *_, int threads) {
	struct ght_data *m_args = (struct ght_data*) args->user;
	if (m_args->params_ght->payne_colourstretchmodel == COL_SAT)
		apply_sat_ght_to_fits(fit, m_args->params_ght, FALSE);
	else
		apply_linked_ght_to_fits(fit, fit, m_args->params_ght, FALSE);
	return 0;
}

static int ght_finalize_hook(struct generic_seq_args *args) {
	struct ght_data *data = (struct ght_data *) args->user;
	struct ght_params *ghtp = (struct ght_params *) data->params_ght;
	int retval = seq_finalize_hook(args);
	free(ghtp);
	free(data);
	return retval;
}

void apply_ght_to_sequence(struct ght_data *ght_args) {
	struct generic_seq_args *args = create_default_seqargs(ght_args->seq);
	args->filtering_criterion = seq_filter_included;
	args->nb_filtered_images = ght_args->seq->selnum;
	args->prepare_hook = seq_prepare_hook;
	args->finalize_hook = ght_finalize_hook;
	args->image_hook = ght_image_hook;
	args->stop_on_error = FALSE;
	args->description = _("Generalised Hyperbolic Transfer Function");
	args->has_output = TRUE;
	args->new_seq_prefix = strdup(ght_args->seqEntry);
	args->load_new_sequence = TRUE;
	args->user = ght_args;

	ght_args->fit = NULL;	// not used here

	if (!start_in_new_thread(generic_sequence_worker, args)) {
		free(ght_args->seqEntry);
		free(ght_args);
		free_generic_seq_args(args, TRUE);
	}
}
