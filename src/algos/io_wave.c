/* @(#)io_wave.c	19.1 (ES0-DMD) 02/25/03 13:34:39 */
/*===========================================================================
 Copyright (C) 1995 European Southern Observatory (ESO)

 This program is free software; you can redistribute it and/or
 modify it under the terms of the GNU General Public License as
 published by the Free Software Foundation; either version 2 of
 the License, or (at your option) any later version.

 This program is distributed in the hope that it will be useful,
 but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 GNU General Public License for more details.

 You should have received a copy of the GNU General Public
 License along with this program;
 If not, see <http://www.gnu.org/licenses/>.

 Corresponding concerning ESO-MIDAS should be addressed as follows:
 Internet e-mail: midas@eso.org
 Postal address: European Southern Observatory
 Data Management Division
 Karl-Schwarzschild-Strasse 2
 D 85748 Garching bei Muenchen
 GERMANY
 ===========================================================================*/

/******************************************************************************
 **                   Copyright (C) 1993 by European Southern Observatory
 *******************************************************************************
 **
 **    UNIT
 **
 **    Version: 19.1
 **
 **    Author: Jean-Luc Starck
 **
 **    Date:  03/02/25
 **
 **    File:  io_wave.c
 **
 *******************************************************************************
 **
 **    DESCRIPTION  inpout output routines for the wavelet files
 **    -----------
 **
 *******************************************************************************
 **
 ** wave_io_read (File_Name, Wave_Trans)
 ** char *File_Name;
 ** wave_transf_des *Wave_Trans;
 **
 ** read a wavelet transform file and stores the results in a structure
 **
 ** File_Name = INPUT: file name
 ** Wave_Trans = OUTPUT: wavelet
 **
 *******************************************************************************
 **
 ** wave_io_write (File_Name, Wave_Trans)
 ** char *File_Name;
 ** wave_transf_des *Wave_Trans;
 **
 ** writes a wavelet transform in a file
 **
 ** File_Name = INPUT: file name
 ** Wave_Trans = INPUT: wavelet
 **
 *******************************************************************************
 **
 ** wave_io_free (Wave_Trans)
 ** wave_transf_des *Wave_Trans;
 **
 ** deallocates the memory of a wavelet
 **
 *******************************************************************************
 **
 ** int wave_io_size_data (Nl, Nc, Nbr_Plan, Type_Wave_Transform)
 ** int Nl, Nc, Type_Wave_Transform
 **
 ** computes the necessary memory size for a wavelet transform algorithm
 ** defined by Type_Wave_Transform and for a number of scales Nbr_Plan
 **
 ** Nl, Nc = original image size
 ** Nbr_Plan = number of scales = number of planes
 ** Type_Wave_Transform = chosen wavelet transform algorithm
 **
 *******************************************************************************
 **
 ** wave_io_alloc (Wave_Trans, Type_Transform, Nbr_Plan, Nl, Nc)
 ** wave_transf_des *Wave_Trans;
 ** int Type_Transform;
 ** int Nbr_Plan, Nl, Nc;
 **
 ** allocates the memory for a wavelet transform algorithm
 ** defined by Type_Wave_Transform and for a number of scales Nbr_Plan
 **
 ** Nl, Nc = original image size
 ** Nbr_Plan = number of scales = number of planes
 ** Type_Wave_Transform = chosen wavelet transform algorithm
 **
 ******************************************************************************/

#include <errno.h>
#include <stdio.h>
#include <math.h>
#include <string.h>

#include "core/siril.h"
#include "core/proto.h"
#include "core/siril_log.h"
#include "gui/utils.h"
#include "algos/Def_Math.h"
#include "algos/Def_Mem.h"
#include "algos/Def_Wavelet.h"

// This is bigger than the actual supported maximum, it is only used as a
// sanitization value to prevent memory allocation issues when using a number
// read from a file as an argument to calloc.
#define MAX_NBR_PLANS 10

/****************************************************************************/

int wave_io_size_data(int Nl, int Nc, int Nbr_Plan, int Type_Wave_Transform) {
	int Size;

	switch (Type_Wave_Transform) {
	case TO_PAVE_LINEAR:
	case TO_PAVE_BSPLINE:
		Size = Nbr_Plan * Nl * Nc;
		break;
	default:
		printf("wave_io_read: wrong transform type\n");
		return (1);
		break;
	}
	return (Size);

}
/***************************************************************************/

/* Open the file of a transform.  Its name must finish by .wave, which is added
 * if it is missing. */
static FILE *wave_io_open(const char *File_Name_In, const char *mode) {
	gchar *File_Name = g_str_has_suffix(File_Name_In, ".wave") ?
			g_strdup(File_Name_In) : g_strconcat(File_Name_In, ".wave", NULL);
	FILE *File_Des = g_fopen(File_Name, mode);
	if (File_Des == NULL)
		siril_log_color_message(_("Wavelets: cannot open %s: %s\n"), "red", File_Name, g_strerror(errno));
	g_free(File_Name);
	return File_Des;
}

/****************************************************************************/

int wave_io_read(char *File_Name_In, wave_transf_des *Wave_Trans) {
	FILE *File_Des;
	int Nbr, Nl, Nc, Nbr_Plan, Size;
	char *Ptr;

	/* open the file */
	File_Des = wave_io_open(File_Name_In, "rb");
	if (File_Des == NULL)
		return 1;

	/* read the descriptor */
	Nbr = fread((char *) Wave_Trans, sizeof(wave_transf_des), 1, File_Des);

	if (Nbr <= 0) {
		siril_log_color_message(_("Wavelets: cannot read %s\n"), "red", File_Name_In);
		fclose(File_Des);
		return 1;
	}

	Nl = Wave_Trans->Nbr_Ligne;
	Nc = Wave_Trans->Nbr_Col;
	Nbr_Plan = Wave_Trans->Nbr_Plan;

	if (Nbr_Plan <= 0 || Nbr_Plan > MAX_NBR_PLANS) {
		siril_log_color_message(_("Wavelets: invalid file %s\n"), "red", File_Name_In);
		fclose(File_Des);
		return 1;
	}

	if (Nl < 1 || Nc < 1 || Nl > MAX_IMAGE_DIM || Nc > MAX_IMAGE_DIM) {
		siril_log_color_message(_("Wavelets: invalid file %s\n"), "red", File_Name_In);
		fclose(File_Des);
		return 1;
	}
	switch (Wave_Trans->Type_Wave_Transform) {
	case TO_PAVE_LINEAR:
	case TO_PAVE_BSPLINE:
		Size = Nbr_Plan * Nl * Nc;
		(Wave_Trans->Pave).Data = f_vector_alloc(Size);
		Ptr = (char *) ((Wave_Trans->Pave).Data);
		Nbr = fread(Ptr, sizeof(float), Size, File_Des);
		if (Nbr <= 0) {
			siril_log_color_message(_("Wavelets: cannot read %s\n"), "red", File_Name_In);
			fclose(File_Des);
			return 1;
		}
		break;
	default:
		printf("wave_io_read: wrong transform type\n");
		fclose(File_Des);
		return 1;
	}
	if (fclose(File_Des) != 0) {
		siril_log_color_message(_("Wavelets: cannot read %s\n"), "red", File_Name_In);
		return 1;
	}
	return 0;
}

/****************************************************************************/

int wave_io_write(char *File_Name_In, wave_transf_des *Wave_Trans) {
	FILE *File_Des;
	int Nbr, Nl, Nc, Nbr_Plan, Size;
	char *Ptr;

	/* open the file */
	File_Des = wave_io_open(File_Name_In, "wb");
	if (File_Des == NULL)
		return 1;

	/* write the descriptor */
	Nbr = fwrite((char *) Wave_Trans, sizeof(wave_transf_des), 1, File_Des);
	if (Nbr <= 0) {
		siril_log_color_message(_("Wavelets: cannot write %s\n"), "red", File_Name_In);
		fclose(File_Des);
		return 1;
	}

	Nl = Wave_Trans->Nbr_Ligne;
	Nc = Wave_Trans->Nbr_Col;
	Nbr_Plan = Wave_Trans->Nbr_Plan;

	switch (Wave_Trans->Type_Wave_Transform) {
	case TO_PAVE_LINEAR:
	case TO_PAVE_BSPLINE:
		Ptr = (char *) ((Wave_Trans->Pave).Data);
		Size = Nbr_Plan * Nl * Nc;
		Nbr = fwrite(Ptr, sizeof(float), Size, File_Des);
		if (Nbr <= 0) {
			siril_log_color_message(_("Wavelets: cannot write %s\n"), "red", File_Name_In);
			fclose(File_Des);
			return 1;
		}
		break;
	default:
		printf("wave_io_write: wrong transform type\n");
		fclose(File_Des);
		return 1;
	}
	if (fclose(File_Des) != 0) {
		siril_log_color_message(_("Wavelets: cannot write %s\n"), "red", File_Name_In);
		return 1;
	}
	return 0;
}

/****************************************************************************/

int wave_io_free(wave_transf_des *Wave_Trans) {
	switch (Wave_Trans->Type_Wave_Transform) {
	case TO_PAVE_LINEAR:
	case TO_PAVE_BSPLINE:
		if ((Wave_Trans->Pave).Data)
			free((char *) ((Wave_Trans->Pave).Data));
		break;
	default:
		printf("wave_io_free: wrong transform type\n");
		return 1;
		break;
	}
	return 0;
}

/****************************************************************************/

int wave_io_alloc(wave_transf_des *Wave_Trans, int Type_Transform, int Nbr_Plan,
		int Nl, int Nc) {
	int Size;

	Wave_Trans->Nbr_Ligne = Nl;
	Wave_Trans->Nbr_Col = Nc;
	Wave_Trans->Nbr_Plan = Nbr_Plan;
	Wave_Trans->Type_Wave_Transform = Type_Transform;
	Wave_Trans->Pyramid.Freq_Coup = (float) 1;

	switch (Wave_Trans->Type_Wave_Transform) {
	case TO_PAVE_LINEAR:
	case TO_PAVE_BSPLINE:
		Size = Nbr_Plan * Nl * Nc;
		(Wave_Trans->Pave).Data = f_vector_alloc(Size);
		break;
	default:
		printf("wave_io_alloc: wrong transform type\n");
		return 1;
		break;
	}
	return 0;
}

/****************************************************************************/
