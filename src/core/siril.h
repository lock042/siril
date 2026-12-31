#ifndef SIRIL_H
#define SIRIL_H
#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#include <stdint.h>

#include <gio/gio.h>
#include <glib.h>
#include <glib/gstdio.h>
#include <gsl/gsl_histogram.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <fitsio.h>	// fitsfile
#include <libintl.h>

#include "core/settings.h"

#if defined(__cplusplus)
  #define STATIC_ASSERT(cond, msg) static_assert(cond, msg)
#else
  #define STATIC_ASSERT(cond, msg) _Static_assert(cond, msg)
#endif

#define _(String) gettext (String)
#define gettext_noop(String) String
#define N_(String) gettext_noop (String)

#if defined(__clang__)
  #define FAST_MATH_PUSH _Pragma("clang fp contract(fast)")
  #define FAST_MATH_POP  _Pragma("clang fp contract(off)")
#elif defined(__GNUC__)
  #define FAST_MATH_PUSH _Pragma("GCC optimize(\"fp-contract=fast\")")
  #define FAST_MATH_POP  _Pragma("GCC optimize(\"fp-contract=off\")")
#else
  #define FAST_MATH_PUSH
  #define FAST_MATH_POP
#endif

#ifdef SIRIL_OUTPUT_DEBUG
#define DEBUG_TEST 1
#else
#define DEBUG_TEST 0
#endif

#define START_TIMER struct timeval t_start, t_end ; gettimeofday(&t_start, NULL)
#define END_TIMER gettimeofday(&t_end, NULL); show_time(t_start, t_end)

#if defined (HAVE_FFTW3F_OMP) || defined (HAVE_FFTW3F_THREADS)
#define HAVE_FFTW3F_MULTITHREAD
#endif

/* https://stackoverflow.com/questions/1644868/define-macro-for-debug-printing-in-c */
#define siril_log_debug(fmt, ...) \
	do { if (DEBUG_TEST) fprintf(stdout, fmt, ##__VA_ARGS__); } while (0)

#define PRINT_ALLOC_ERR fprintf(stderr, "Out of memory in %s (%s:%d) - aborting\n", __func__, __FILE__, __LINE__)
#define PRINT_ANOTHER_THREAD_RUNNING siril_log_message(_("Another task is already in progress, ignoring new request.\n"))

#ifndef __cplusplus
// excluding from C++ because it conflicts with stl
#undef max
#define max(a,b) \
   ({ __typeof__ (a) _a = (a); \
       __typeof__ (b) _b = (b); \
     _a > _b ? _a : _b; })

#undef min
#define min(a,b) \
   ({ __typeof__ (a) _a = (a); \
       __typeof__ (b) _b = (b); \
     _a < _b ? _a : _b; })


#define SWAPD(a,b) { double temp = (a); (a) = (b); (b) = temp; }

#define SQR(x) ((x)*(x))
#endif
#define RADCONV (((3600.0 * 180.0) / G_PI) / 1.0E3)

// Used for sanity checking reported sizes from image files.
// Not a guarantee that the file will fit in memory
#define MAX_IMAGE_DIM 100000

#define USHRT_MAX_DOUBLE ((double)USHRT_MAX)
#define SHRT_MAX_DOUBLE ((double)SHRT_MAX)
#define USHRT_MAX_SINGLE ((float)USHRT_MAX)
#define SHRT_MAX_SINGLE ((float)SHRT_MAX)
#define UCHAR_MAX_DOUBLE ((double)UCHAR_MAX)
#define UCHAR_MAX_SINGLE ((float)UCHAR_MAX)
#define INV_USHRT_MAX_SINGLE .000015259022f	 // 1/65535
#define INV_UCHAR_MAX_SINGLE .0039215686f	 // 1/255
#define INV_USHRT_MAX_DOUBLE .000015259022	 // 1/65535
#define INV_UCHAR_MAX_DOUBLE .0039215686	 // 1/255

#define BYTES_IN_A_MB 1048576	// 1024*1024

#define SEQUENCE_DEFAULT_INCLUDE TRUE	// select images by default

typedef unsigned char BYTE;	// default type for image display data
typedef unsigned short WORD;	// default type for internal image data

#define MAX_REF_STARS 50	// uchar
#define DEFAULT_MAX_REF_STARS 19	// reference stars taken from a star list by default
#define MAX_SEQPSF MAX_REF_STARS// max number of stars for which seqpsf can be run
				// if we use seqpsf for the light curve, we must allow as many as MAX_REF_STARS

#define CMD_HISTORY_SIZE 50	// size of the command line history

#define ZOOM_MAX	128
#define ZOOM_MIN	0.03125
#define ZOOM_IN		1.5
#define ZOOM_OUT	1.0 / ZOOM_IN
#define ZOOM_NONE	1.0
#define ZOOM_FIT	-1.0	// or any value < 0
#define ZOOM_DEFAULT	ZOOM_FIT

/* Some statistic constants */
#define AVGDEV_NORM 1.2533
#define MAD_NORM 1.4826
#define BWMV_NORM 0.9901
#define PBMV_NORM 0.9709
#define SN_NORM 1.1926
#define QN_NORM 2.2191

typedef struct _SirilDialogEntry SirilDialogEntry;

// typedef for an args destructor function, for use in free_generic_seq_args and
// free_generic_img_args
typedef void (*destructor)(void *);

#if (defined _WIN32) || (defined(OS_OSX))
#define SIRIL_EOL "\r\n"
#else
#define SIRIL_EOL "\n"
#endif

typedef enum {
	DETAILED,
	SUMMARY
} log_hook_detail;

typedef enum {
	RESPONSE_CANCEL = 1,
	RESPONSE_CLIP,
	RESPONSE_RESCALE_CLIPNEG,
	RESPONSE_RESCALE_ALL
} OverrangeResponse;

/* Main window tab indices — used by gui_iface.switch_to_tab() */
typedef enum {
	FILE_CONVERSION,
	IMAGE_SEQ,
	PRE_PROC,
	REGISTRATION,
	PLOT,
	STACKING,
	OUTPUT_LOGS
} main_tabs;

typedef enum {
	TYPEUNDEF = (1 << 1),
	TYPEFITS = (1 << 2),
	TYPETIFF = (1 << 3),
	TYPEBMP = (1 << 4),
	TYPEPNG = (1 << 5),
	TYPEJPG = (1 << 6),
	TYPEHEIF = (1 << 7),
	TYPEPNM = (1 << 8),
	TYPEPIC = (1 << 9),
	TYPERAW = (1 << 10),
	TYPEXISF = (1 << 11),
	TYPEJXL = (1 << 12),
	TYPEAVIF = (1 << 13),
	/* FLIS = FITS Layered Image Specification — a constrained FITS file
	 * carrying a multi-layer image stack.  On *open*, a FLIS file is
	 * recognised as TYPEFITS (it satisfies the FITS spec) and readfits
	 * delegates to load_flis based on the FLIS=T header keyword.  On
	 * *save* the file is likewise a TYPEFITS one with a FITS extension;
	 * whether save_flis or savefits writes it is chosen by
	 * flis_save_document(), not by this type. */
	TYPEFLIS = (1 << 14),
	TYPEAVI = (1 << 20),
	TYPESER = (1 << 21)
} image_type;

/* indices of the image data layers */
#define BW_LAYER 	0
#define RLAYER		0
#define GLAYER		1
#define BLAYER		2
#define RGB_LAYER 	3

/* indices of the viewports (graphical elements) */
#define BW_VPORT 	0
#define RED_VPORT 	0
#define GREEN_VPORT 	1
#define BLUE_VPORT 	2
#define RGB_VPORT 	3
#define MASK_VPORT 4
#define MAXGRAYVPORT 	3	// 3 gray vports supported only (R, G, B)
#define MAXCOLORVPORT	1	// 1 color vport supported only (RGB)
#define MAXMASKVPORT	1	// 1 vport supported for mask display
#define MAXVPORT 	MAXGRAYVPORT + MAXCOLORVPORT + MAXMASKVPORT

/* defines for copyfits actions — a bitmask (passed as unsigned int).
 * Individual bits select one element to copy; the groupings below the
 * line are just OR-combinations, not new bits. */
#define CP_INIT		0x0001	// initialize data array with 0s
#define CP_ALLOC	0x0002	// reallocs data array
#define CP_COPYA	0x0004	// copy data array content (also stats and ICC profile)
#define CP_FORMAT	0x0008	// copy the scalar metadata keywords (clones them, then nulls the heap-owned pointers — copy those with the CP_* below)
#define CP_COPYMASK	0x0010	// copy the mask
#define CP_EXPAND	0x0020	// expands a one-channel to a three channels
/* heap-owned metadata elements, each deep-copied independently */
#define CP_WCS		0x0040	// deep-copy the WCS solution (wcslib)
#define CP_HEADER	0x0080	// copy the raw FITS header text
#define CP_HISTORY	0x0100	// copy the HISTORY list
#define CP_UNKNOWNKEYS	0x0200	// copy the unparsed ("unknown") keywords
#define CP_DATES	0x0400	// copy DATE and DATE-OBS
/* convenience groupings */
#define CP_METADATA_HEAP	(CP_WCS | CP_HEADER | CP_HISTORY | CP_UNKNOWNKEYS | CP_DATES)	// every heap-owned metadata element
#define CP_DEEPCOPY		(CP_COPYA | CP_FORMAT | CP_COPYMASK | CP_METADATA_HEAP)	// deep-copy every element into an already-sized destination; OR with CP_ALLOC to also (re)allocate its data buffer (e.g. a fresh or stack-allocated fits)

#define PREVIEW_NB 2

/* special values for com.seq.current, the currently loaded image of the
 * sequence. Negative values can be used to indicate that a specific image is
 * loaded while there is a sequence or not in com.seq */
#define RESULT_IMAGE -1		// used as current image index in a sequence
				// when the result of a processing is displayed
#define UNRELATED_IMAGE -2	// image loaded while a sequence was loaded too
#define SCALED_IMAGE -3		// the single image has a different size than
				// the loaded sequence

#define MAX_STARS 200000	// maximum length of com.stars
#define MAX_STARS_FITTED 2000	// maximum number of stars fitted for registration
#define MIN_STARS_FITTED 100	// minimum number of stars fitted for registration
#define DEF_BOX_RADIUS 5	// default radius of the box in starfinder_conf

#define INDEX_MAX 65535		// maximum index for images

typedef struct sequ sequence;
typedef struct ffit fits;
typedef struct guiinf guiinfo;
typedef struct cominf cominfo;
typedef struct historic_struct historic;
typedef struct fwhm_struct psf_star;
typedef struct photometry_struct photometry;
typedef struct tilt_struct sensor_tilt;

/* FLIS forward declarations — full definitions live in io/image_format_flis.h.
 * Declaring them here lets non-GUI code reference the types from `single` and
 * `historic_struct` without pulling in the FLIS header. */
typedef struct _flis_layer_t       flis_layer_t;
typedef struct _flis_group_t       flis_group_t;
typedef struct flis_layer_props_t  flis_layer_props_t;
typedef struct _layermask_t        layermask_t;

typedef struct _mask_t {
	uint8_t bitpix;
	void *data;
} mask_t; // A typedef for the mask

typedef struct {
	double x, y;
} point;

typedef struct {
	float x, y;
} pointf;

typedef struct {
	int x, y;
} pointi;

typedef struct _UserPolygon {
	int id;
	int n_points;
	point *points;
	double color[4]; /* RGBA components in [0, 1], indexed [R, G, B, A] */
	gboolean fill;
	gchar *legend;
} __attribute__((packed)) UserPolygon;

/* global structures */

typedef enum {
	BOOL_NOT_SET = -1,
	BOOL_FALSE = 0,
	BOOL_TRUE = 1,
} super_bool;

/* same order as in the combo box 'comboExport' */
typedef enum {
	EXPORT_FITS,
	EXPORT_FITSEQ,
	EXPORT_TIFF,
	EXPORT_SER,
	EXPORT_AVI,
	EXPORT_MP4,
	EXPORT_MP4_H265,
	EXPORT_WEBM_VP9
} export_format;

typedef enum {
	LINEAR_DISPLAY,
	LOG_DISPLAY,
	SQRT_DISPLAY,
	SQUARED_DISPLAY,
	ASINH_DISPLAY,
	STF_DISPLAY,
	HISTEQ_DISPLAY
} display_mode;
#define DISPLAY_MODE_MAX HISTEQ_DISPLAY

typedef enum {
	NORMAL_COLOR,
	RAINBOW_COLOR
} color_map;

typedef enum {
	CLIP,
	RESCALE,
	RGBBLEND,
	RESCALEGLOBAL
} clip_mode_t;

typedef enum {
	MIPSLOHI,
	MINMAX,
	USER
} sliders_mode;

/* Script file extensions — defined here so non-GUI code can check without
 * pulling in gui/script_menu.h. */
#define SCRIPT_EXT    "ssf"
#define PYSCRIPT_EXT  "py"
#define PYCSCRIPT_EXT "pyc"

typedef enum {
	OPEN_IMAGE_ERROR = -1,
	OPEN_IMAGE_OK = 0,
	OPEN_IMAGE_CANCEL = 10,
} open_image_status;

typedef enum {
	OPENCV_NEAREST = 0,
	OPENCV_LINEAR = 1,
	OPENCV_CUBIC = 2,
	OPENCV_AREA = 3,
	OPENCV_LANCZOS4 = 4,
	OPENCV_NONE = 5 // this one will use the pixel-wise shift transform w/o opencv
} opencv_interpolation;

// Feather mode enum
typedef enum {
	FEATHER_INNER,	// Feather inward from the edge
	FEATHER_OUTER,	// Feather outward from the edge
	FEATHER_EDGE	// Feather equally inward and outward
} feather_mode;

typedef enum {
	SEQ_REGULAR = 0,
	SEQ_SER = 1,
	SEQ_FITSEQ = 2,
#ifdef HAVE_FFMS2
	SEQ_AVI = 3,
#endif
	SEQ_INTERNAL = 4
} sequence_type;

typedef enum {
	MULTI_THREADED = 0,	// equivalent to com.max_threads
	SINGLE_THREADED = 1
	/* and higher values are the number of threads */
} threading_type;

typedef enum {
	RICE_COMP,
	GZIP1_COMP,
	GZIP2_COMP,
	HCOMPRESS_COMP
} compression_mode;

typedef enum {
	EXT_NONE,
	EXT_ASNET,
	EXT_PYTHON,
	INT_PROC_THREAD
} external_program;

typedef enum {
	SCALING_NONE,
	SCALING_HA_UP,
	SCALING_OIII_DOWN
} extraction_scaling;

typedef enum {
	DISTO_UNDEF,	// No distortion
	DISTO_IMAGE,	// Distortion from current image
	DISTO_FILE,	// Distortion from given file
	DISTO_MASTER,	// Distortion from master files
	DISTO_FILES,	// Distortion stored in each file (true only from seq platesolve, even with no distortion, it will be checked upon reloading)
	DISTO_FILE_COMET // special for cometary alignment, to be detected by apply reg. Enables to
} disto_source;

// defined in src/io/pythonmodule.h
typedef struct _Connection Connection;

/* image data, exists once for each image */
typedef struct {
	int filenum;		/* real file index in the sequence, i.e. for mars9.fit = 9 */
	gboolean incl;		/* selected in the sequence, included for future processings? */
	GDateTime *date_obs;	/* date of the observation, processed and copied from the header */
	double airmass;		/* airmass of the image, used in photometry */
	int rx, ry;
} imgdata;

/* this structure is used to characterize the statistics of the image */
typedef struct {
	long total,	// number of pixels
	     ngoodpix;	// number of non-zero pixels
	double mean, median, sigma, avgDev, mad, sqrtbwmv,
	       location, scale, min, max, normValue, bgnoise;
	gint _nb_refs;	// reference counting for data management
} imstats;

/* this structure is used to characterize the statistics of the overalps in a sequence of images */
typedef struct {
	int i, j;
	size_t Nij;
	rectangle areai, areaj;
	float medij, medji;
	float madij, madji;
	float locij, locji;
	float scaij, scaji;
} overlap_stats_t;

typedef struct {
	double h00, h01, h02;
	double h10, h11, h12;
	double h20, h21, h22;
	int pair_matched;
	int Inliers;
} Homography;

/* registration data, exists once for each image and each layer */
typedef struct {
	psf_star *fwhm_data;	// used in PSF/FWHM registration, not saved
	float fwhm;		// copy of fwhm->fwhmx, used as quality indicator, saved data
	float weighted_fwhm;	// used to exclude spurious images.
	float roundness;	// fwhm->fwhmy / fwhm->fwhmx, 0 when uninit, ]0, 1] when set
	double quality;
	float background_lvl;
	int number_of_stars;
	Homography H;
	float psf_flux;		// median ratio of fluxes with the reference / noise, for PSF weighting
	float psf_mean_flux;	// median ratio of amplitudes with the reference / noise, for PSF weighting
} regdata;

// to be stored in the seq file
typedef struct {
	disto_source index; // disto_source enum
	gchar *filename; // filename if DISTO_FILE
	pointf velocity; // shift velocity if DISTO_FILE_COMET
} disto_params;

// Early declaration
struct generic_img_args;

/* see explanation about sequence and single image management in io/sequence.c */

struct sequ {
	char *seqname;		// name of the sequence, as in name.seq
	int number;		// number of images in the sequence
	int selnum;		// number of selected images in the sequence
	int fixed;		// fixed length of image index in filename (like %3d)
	int nb_layers;		// number of layers embedded in each image file, -1 if unknown
	unsigned int rx;	// first image width (or ref if set)
	unsigned int ry;	// first image height (or ref if set)
	gboolean is_variable;	// sequence has images of different sizes (imgparam->r[xy])
	gboolean mixed_channels;	// internal sequence with mono and colour images, nb_layers is for regparam and stats only
	gboolean is_drizzle; 	// sequence is a drizzle sequence, weights files are stored in ./drizzletmp
	gboolean ext_ref;	// H matrices are absolute (relative to an external reference image)
	gchar *ext_ref_path;	// path to the external reference image used for registration
	unsigned int ext_ref_rx;	// external reference image width (or ref if set)
	unsigned int ext_ref_ry;	// external reference image height (or ref if set)
	int bitpix;		// image pixel format, from fits
	int reference_image;	// reference image for registration
	imgdata *imgparam;	// a structure for each image of the sequence
	regdata **regparam;	// *regparam[nb_layers], may be null if nb_layers is unknown
	imstats ***stats;	// statistics of the images for each layer, may be null too
	overlap_stats_t **ostats;	// statistics of the overlaps for each layer, may be null too
	/* in the case of a CFA sequence, depending on the opening mode, we cannot store
	 * and use everything that was in the seqfile, so we back them up here */
	regdata **regparam_bkp;	// *regparam[3], null if nothing to back up
	imstats ***stats_bkp;	// statistics of the images for 3 layers, may be null too
	disto_params *distoparam;	// the distortion parameters used for the registration if any, one per layer
	char* cached_ext;	// FIT sequences only: cache the ext to speed up filename search

	/* beg and end are used prior to imgparam allocation, hence their usefulness */
	int beg;		// imgparam[0]->filenum
	int end;		// imgparam[number-1]->filenum
	double exposure;	// exposure of frames (we assume they are all identical)
	gboolean fz;
	sequence_type type;
	struct ser_struct *ser_file;
	gboolean cfa_opened_monochrome;	// in case the CFA SER was opened in monochrome mode
	struct fits_sequence *fitseq_file; // FITS sequence data structure
#ifdef HAVE_FFMS2
	struct film_struct *film_file;
	const char *ext;	// extension of video, NULL if not video
#endif
	fits **internal_fits;	// for INTERNAL sequences: images references. Length: number
	fitsfile **fptr;	// file descriptors for open-mode operations
#ifdef _OPENMP
	omp_lock_t *fd_lock;	// locks for open-mode threaded operations
#endif

	int current;		// file number currently loaded in gfit (or displayed)

	/* registration previsualisation and manual alignment data */
	int previewX[PREVIEW_NB], previewY[PREVIEW_NB];	// center, -1 is uninitialized value
	int previewW[PREVIEW_NB], previewH[PREVIEW_NB];	// 0 is uninitialized value

	gboolean needs_saving;	// a dirty flag for the sequence, avoid saving it too often
	gboolean reg_invalidated; // a flag to detect if regframe can be plotted

	psf_star **photometry[MAX_SEQPSF+1];// psf for multiple stars for all images
	int reference_star;	// reference star for apparent magnitude (index of photometry)
	double reference_mag;	// reference magnitude for the reference star
	double photometry_colors[MAX_SEQPSF][3]; // colors for each photometry curve
};

/* this struct is used to manage data associated with a single image loaded, outside a sequence */
typedef struct {
	char *filename;		// the name of the file
	gboolean fileexist;	// flag of existing file
	gboolean file_is_flis;	// the file was last read or written as a FLIS (decides what a plain "Save" writes)
	char *comment;		// comment on how the file got there (user load, result...)

	/* ---- FLIS layer list (NULL for plain FITS, non-NULL for FLIS) ----- */
	GSList *layers;		// ordered list of flis_layer_t*, ascending by
				// layer_order; lowest order is the base layer
				// (which defines the canvas dimensions).
	GSList *groups;		// list of flis_group_t*, unsorted. Each group
				// is a named container for a subset of layers.
	gint active_layer;	// index into `layers` of the layer currently
				// bound to `fit` / gfit.  0 when no FLIS loaded.
	gint next_item_id;	// next ITEM_ID to assign to a new layer/group.
				// Initialised to 1; never reused.
	struct flis_kept *flis_kept;	// what the file has that is not known here, to
				// save it again (image_format_flis.c), or NULL

	/* ---- Channel count of the active layer --------------------------- */
	int chans;		// channels in the active layer: 1 for mono,
				// 3 for RGB.  Formerly nb_layers — renamed for
				// clarity now that the field describes the
				// active layer's channels rather than a layer
				// count.  Equals fit->naxes[2]; kept in sync
				// when active_layer changes.

	fits *fit;		// the fits is still gfit, but a reference doesn't
				// hurt.  In FLIS mode, equals the active layer's
				// fit.  Kept in sync when active_layer changes.

	/* ICC Color Management — authoritative store for the current image's
	 * colour profile.  Single-image-only: sequence frames have no profile
	 * (the project does not colour-manage sequence operations).  For FLIS
	 * the same field describes the always-RGB composite — there is no
	 * per-layer profile.  Both fields are persisted to / loaded from the
	 * file at save/load time via the format-specific I/O paths. */
	cmsHPROFILE icc_profile;
	gboolean    color_managed;

	/* §4.2 mask-view radio: which mask source feeds the mask tab + the
	 * tint overlay on image vports.  0 = processing mask (gfit->mask,
	 * the default), 1 = layer mask (active layer's lmask).  Only takes
	 * effect when both sources exist; the panel's radio row is hidden
	 * otherwise. */
	gint flis_mask_view;  /* 0 = PROC, 1 = LAYER */

	/* §7 canvas decoupling: the FLIS canvas is a document property,
	 * independent of any layer.  Every layer (including the base) is
	 * composited at its own dimensions, positioned at position_x/y on
	 * the canvas; pixels not covered by any layer take canvas_bg.
	 *
	 * Populated on FLIS load (from FLISSIZX/Y and CANVASBG, defaulting from the
	 * base layer when those keys are absent — see §7.1 leniency) and
	 * on flis_promote_from_gfit (canvas = the promoted fits dims).
	 * Zero on non-FLIS images. */
	guint canvas_w, canvas_h;
	double canvas_bg_r, canvas_bg_g, canvas_bg_b;

	/* Nondestructive-editing operation log (provenance).  Lazily created on
	 * first capture or FLIS load; freed via nde_history_attach(NULL) in
	 * free_image_data().  All access goes through the nde_history.[ch] API,
	 * which guards it with its own leaf mutex. */
	struct nde_history *nde_history;

	/* Stored pixels its history restarts from (nde_checkpoint.[ch], which
	 * guards them with a mutex of its own).  NULL until there are some. */
	struct nde_checkpoints *nde_checkpoints;

	/* Scripts named by its history that the user agreed to run, until it is
	 * closed (nde_script_consent.[ch]).  NULL until there are some. */
	GHashTable *nde_script_consent;

	/* history of operations, for the FITS header and the undo feature.  They
	 * belong to this image and are freed with it.  Outside undo.c, read them
	 * with undo_get_stack(), which allows for no image being loaded. */
	GList *undo_stack;	// undo history: head = most recent saved state
	GList *redo_stack;	// redo history: head = most recent undone state
} single;

typedef struct {
	char objctra[FLEN_VALUE];
	char objctdec[FLEN_VALUE];
	double ra;
	double dec;
	gboolean pltsolvd;
	char pltsolvd_comment[FLEN_COMMENT];
} wcs_info;

typedef struct {
	double norm[3];			// Normalization value
	char type[FLEN_VALUE];		// spectrum, phase
	char ord[FLEN_VALUE];		// regular, centered
} dft_info;

/* data from QHY Pro rolling shutter cameras with GPSBOX, stored in the header by NINA */
struct gps_rs_data {
	double exposure;			// exposure reported by the SDK, in seconds
	int line_period;			// line cycle time, in nanoseconds (QHY GPS)
	int crop_offset_x, crop_offset_y;
	double end_offset0;			// result of GetQHYCCDRollingShutterEndOffset(0) in µs
	GDateTime *end_vsync_date;		// the timestamp from metadata, probably of Vsync
	int flag;				// the flag from GPS metadata, shifted
	char readout_mode[FLEN_VALUE];

	int ry;			// image height
	int binning;		// binning value
	gboolean top_down;	// track the capture settings and flips
};

typedef enum { DATA_USHORT, DATA_FLOAT, DATA_UNSUPPORTED } data_type;

#define DEFAULT_DOUBLE_VALUE -999.0
#define DEFAULT_FLOAT_VALUE -999.f
#define DEFAULT_INT_VALUE -INT_MAX
#define DEFAULT_UINT_VALUE INT_MAX
#define DEFAULT_USHORT_VALUE 0

typedef struct {
	/* data obtained from the FITS file */
	double bscale, bzero;
	WORD lo;		// MIPS-LO key in FITS file, "Lower visualization cutoff"
	WORD hi;		// MIPS-HI key in FITS file, "Upper visualization cutoff"
	float flo, fhi;		// Same but float format.
	char program[FLEN_VALUE];	// Software that created this HDU
	char filename[FLEN_VALUE];	// Original Filename
	double data_max;		// used to check if 32b float is in the [0, 1] range
	double data_min;		// used to check if 32b float is in the [0, 1] range
	double pixel_size_x, pixel_size_y; // XPIXSZ and YPIXSZ keys
	unsigned int binning_x, binning_y; // XBINNING and YBINNING keys
	char row_order[FLEN_VALUE];
	GDateTime *date, *date_obs;	// creation and acquisition UTC dates
	double mjd_obs;			// date-obs in Julian
	double expstart, expend;	// Julian dates
	struct gps_rs_data *gps_data;	// data for QHY Pro cameras, from NINA
	gboolean date_and_exp_from_gps;	// date_obs and exposure are set from global shutter GPS
	char gps_eutc[FLEN_VALUE];	// backup, see the note in gps_keys_handler_save
	int gps_eflag;			// backup, same
	char filter[FLEN_VALUE];	// FILTER key
	char image_type[FLEN_VALUE];	// IMAGETYP key
	char object[FLEN_VALUE];	// OBJECT key
	char instrume[FLEN_VALUE];	// INSTRUME key
	char telescop[FLEN_VALUE];	// TELESCOP key
	char observer[FLEN_VALUE];	// OBSERVER key
	double centalt, centaz;
	double sitelat, sitelong;	// SITE LAT and LONG as double
	char sitelat_str[FLEN_VALUE];	// SITE LATITUDE key as string
	char sitelong_str[FLEN_VALUE];	// SITE LONGITUDE key as string
	double siteelev;		// SITE ELEVATION key as double
	char bayer_pattern[FLEN_VALUE];	// BAYERPAT key Bayer Pattern if available
	int bayer_xoffset, bayer_yoffset;
	double airmass;			// relative optical path length through atmosphere.
	/* data obtained from FITS or RAW files */
	double focal_length, flength, iso_speed, exposure, aperture, ccd_temp, set_temp;
	double livetime;		// sum of exposures (s)
	guint stackcnt;			// number of stacked frame
	double cvf;			// Conversion factor (e-/adu)
	int key_gain, key_offset;	// Gain, Offset values read in camera headers.
	char focname[FLEN_VALUE];	// focuser name
	int focuspos, focussz;
	double foctemp;

	/* Plate Solving data */
	wcs_info wcsdata;		// data from the header
	struct wcsprm *wcslib;		// struct of the lib

	/* data used in the Fourier space */
	dft_info dft;
} fkeywords;

struct ffit {
	unsigned int rx;	// image width	(naxes[0])
	unsigned int ry;	// image height	(naxes[1])
	int bitpix;		// current bitpix of loaded data
	int orig_bitpix;	// original bitpix of the file
	/* bitpix can take the following values:
	 * BYTE_IMG	(8-bit byte pixels, 0 - 255)
	 * SHORT_IMG	(16 bit signed integer pixels)
	 * USHORT_IMG	(16 bit unsigned integer pixels)	(used by Siril, a bit unusual)
	 * LONG_IMG	(32-bit integer pixels)
	 * FLOAT_IMG	(32-bit floating point pixels)
	 * DOUBLE_IMG	(64-bit floating point pixels)
	 * http://heasarc.nasa.gov/docs/software/fitsio/quick/node9.html
	 */
	int naxis;		// number of dimensions of the image
	long naxes[3];		// size of each dimension
	/* naxes[0] is rx, naxes[1] is ry
	 * Then, for gray images, naxes[2] is unused in FITS but set to 1, and naxis is 2.
	 * For RGB images, naxes[2] is 3 and naxis is 3.
	 * */

	fkeywords keywords;	// keywords structure
	gboolean checksum;	// flag to save checksum

	char *header;		// entire header of the FITS file. NULL for non-FITS file.
	gchar *unknown_keys;	// list of unknown keys

	/* data computed or set by Siril */
	imstats **stats;	// stats of fit for each layer, null if naxes[2] is unknown
	double mini, maxi;	// min and max of the stats->max[3]
	float neg_ratio;	// ratio of pixels with a negative value on total number of pixels

	fitsfile *fptr;		// file descriptor. Only used for file read and write.

	data_type type;		// use of data or fdata is managed by this
	WORD *data;		// 16-bit image data (depending on image type)
	WORD *pdata[3];		// pointers on data, per layer data access (RGB)
	float *fdata;		// same with float
	float *fpdata[3];	// same with float

	gboolean top_down;	// image data is stored top-down, normally false for FITS, true for SER
	gboolean debayer_checked; // whether bayer pattern has already been checked and adjusted or not. This is set true for SER upon opening, not for other formats
	unsigned int orig_ry;	// original ry of the image (only set when reading partial)
	int x_offset, y_offset;	// x and y offset of partial read wrt to original image
	gboolean focalkey, pixelkey; // flag to define if pixel and focal lengths were read from prefs or from the header keys

	GSList *history;	// HISTORY comments of FITS file, list of gchar *

	/* ICC color management state is no longer stored per-fits; it lives
	 * on com.uniq (see icc_profile.h current_*_icc_* accessors).  Sequence
	 * frames and intermediate buffers operate without colour profile
	 * tracking — the project explicitly excludes colour management from
	 * sequence operations. */
	mask_t* mask; // Mask for image operations
	gboolean mask_active;	// Whether or not the mask is active

	/* GRWLock for thread safety. Most issues around concurrent access to gfit are protected against by
	 * the processing thread system fed by start_in_new_thread, which will only handle jobs serially.
	 * However this does not protect against access from python connection threads, which only protects
	 * pixel data access using `with siril.image_lock()`, and it doesn't protect against access from
	 * idle functions.
	 *
	 * The GRWLock is only ever needed to control access to public fits structs (currently only gfit).
	 * It is initialized properly as long as a fits* is allocated using calloc() or a fits is initialized
	 * to { 0 }, and it MUST only ever be interacted with using g_rwlock_* functions to lock and unlock
	 * for reading and writing. The lock is NOT copied from a source OR overwritten in a target by copyfits()
	 *
	 * Locking is done in high level functions, typically generic_*_worker or the simple threaded functions
	 * that are run directly using start_in_new_thread as they don't require the full generic worker
	 * framework. It should be avoided in low level fits handling functions as this is likely to cause
	 * deadlocks.
	 *
	 * rwlock *MUST* be the last member in the struct
	 */
	GRWLock rwlock; // Protects concurrent access to this fits from processing workers and Python threads
};

STATIC_ASSERT(
    offsetof(struct ffit, rwlock) == sizeof(struct ffit) - sizeof(((struct ffit *)0)->rwlock),
    "rwlock must remain the last field in struct ffit"
);

typedef enum {
	SPCC_RED = 1 << RLAYER,
	SPCC_GREEN = 1 << GLAYER,
	SPCC_BLUE = 1 << BLAYER,
	SPCC_CLEAR = SPCC_RED | SPCC_GREEN | SPCC_BLUE,
	SPCC_INVIS = 1 << 7
} spcc_channel;

/* Filter spectral responses are defined by unevenly spaced frequency samples
 * and accompanying spectral responses corresponding to the sampling points. */
typedef struct _spcc_object {
	gchar *model;
	gchar *name;
	gchar *filepath;
	gchar *comment; // optional comment
	gboolean is_dslr; // optional flag to indicate if a DSLR, defaults to FALSE
	int index; // index in the JSON file
	int type;
	int quality;
	spcc_channel channel;
	gchar *manufacturer;
	gchar *source;
	int version;
	gboolean arrays_loaded;
	double *x;  // Wavelength array
	double *y;  // Quantity array
	int n; // Number of points in x and y
} spcc_object;

typedef struct _osc_sensor {
	spcc_object channel[3];
} osc_sensor;

struct spcc_data_store {
	GList *mono_sensors;
	GList *osc_sensors;
	GList *mono_filters[4]; // R, G, B, Lum
	GList *osc_lpf;
	GList *osc_filters;
	GList *wb_ref;
};

/* xpsampdata provides a fixed size struct matched to hold 2nm-spaced data between
 * 336-1020nm for use with Gaia DR3 xp_sampled data products. */
#define XPSAMPLED_LEN 343
typedef struct _xpsampdata {
	const double *x;
	double y[XPSAMPLED_LEN];
} xpsampled;

typedef enum {
	CUT_MONO,
	CUT_COLOR
} cut_mode;

typedef struct {
	guint major_version;
	guint minor_version;
	guint micro_version;
	guint patched_version;
	gboolean beta_version;
	gboolean rc_version;
} version_number;

typedef struct cut_struct {
	point cut_start;			// point marking start of cut line
	point cut_end;			// point dragged while selecting the cut line
	point cut_wn1;				// point for wavenumber 1 for spectroscopic cut
	point cut_wn2;				// point for wavenumber 2 for spectroscopic cut
	gboolean cut_measure;		// Whether or not to measure cuts
	double wavenumber1;
	double wavenumber2;
	gboolean plot_as_wavenumber; // If true, plot as wavenumber; if false, plot as wavelength
	gboolean tri;
	gboolean cfa;
	cut_mode mode;
	int width;
	int step;
	int bg_poly_order;	// polynomial order for background removal
	gboolean plot_spectro_bg;
	gboolean display_graph;
	gboolean save_png_too; // Only takes effect if display_graph == TRUE - ignored otherwise
	char* filename;
	gchar* title; // this is the working copy of the title
	gchar* user_title; // this is the title set by the user, may include brackets
	gboolean title_has_sequence_numbers;
	fits* fit;
	sequence* seq;
	int imgnumber;
	gboolean save_dat;
	gboolean pref_as;
	int vport;
} cut_struct;

// Used in a GSList so we can choose what to stop if multiple children are running
typedef struct _child_info {
	GPid childpid; // Platform-agnostic way to store the child PID
	external_program program; // type of program, eg EXT_ASNET, EXT_PYTHON etc
	gchar *name; // argv[0], i.e. the executable name
	GDateTime *datetime; // start time of program - distinguishes between multiple children with the same argv0
} child_info;

/* What geometry operations modify with the pixels, in all the undo entries
 * that restore them. */
typedef struct {
	double focal_length;
	double pixel_size_x, pixel_size_y;
	unsigned int binning_x, binning_y;
	char row_order[FLEN_VALUE];
	char bayer_pattern[FLEN_VALUE];
	int bayer_xoffset, bayer_yoffset;
	gboolean mask_active;
} undo_keywords;

/* Per-layer snapshot within a compound (multi-layer) undo entry.
 * Used by undo_save_flis_multi_layer() for operations such as registration
 * or layer matching that atomically change multiple layers at once.
 * Defined here rather than in image_format_flis.h because historic_struct
 * (below) carries an array of these. */
typedef struct {
	gint            flis_layer_id;   /* item_id of the layer */
	char           *filename;        /* pixel swap file path, or NULL */
	char           *mask_filename;   /* processing mask swap file, or NULL */
	uint8_t         mask_bitpix;
	int             rx, ry, nchans;
	data_type       type;
	wcs_info        wcsdata;
	struct wcsprm  *wcslib;
	undo_keywords   keywords;
	cmsHPROFILE     icc_profile;
	gint            position_x;
	gint            position_y;
	flis_layer_props_t *layer_props; /* full props snapshot, always set */
	/* If TRUE, only layer_props is restored on undo; pixel, mask, and
	 * lmask data are not touched.  Used by undo_save_flis_multi_layer_props(). */
	gboolean        props_only;
	gboolean        with_place;      /* restored whatever the entry's changes are:
	                                  * a script changed the size of the layer */
	gint            lmask_item_id;   /* which masks these are (0: none) */
	gint            pmask_item_id;
	/* Layer mask snapshot for compound undo (NULL = no lmask at save time) */
	gchar          *lmask_filename;
	size_t          lmask_w;
	size_t          lmask_h;
	guint8          lmask_bitpix;
} historic_layer_entry_t;

/* A stored layer mask; no filename: there was none */
typedef struct {
	gchar   *filename;
	size_t   w, h;
	guint8   bitpix;
	gboolean active;
	gint     item_id;
} historic_lmask_t;

/* A mask of the linked duplicate @layer_id that is not the one of its source */
typedef struct {
	gint     layer_id;
	gboolean processing;        /* the processing mask, not the layer mask */
	historic_lmask_t mask;
} historic_copy_mask_t;

struct historic_struct {
	/* Main pixel snapshot — since convergence phase C2 this lives in the
	 * shared refcounted snapshot store (core/nde/nde_snapstore.h): the entry
	 * owns one reference; NULL means the flavour saved no pixels
	 * (props-only, icc-only, reorder, pmask-only...).  Masks below and the
	 * compound per-layer entries keep the legacy fd/filename swap files
	 * (delete-on-close for orphan-safety; filename-mode for compound
	 * entries because N open fds per entry would blow the fd limit). */
	struct nde_snap *snap;
	int mask_fd;        /* open fd for the mask swap file; -1 if filename used or none */
	char *mask_filename;/* path to mask swap file; non-NULL only in filename-mode */
	char history[FLEN_VALUE];
	int rx, ry, nchans;
	data_type type;
	uint8_t mask_bitpix;
	wcs_info wcsdata;
	struct wcsprm *wcslib;
	undo_keywords keywords;
	cmsHPROFILE icc_profile;
	gboolean spcc_applied;

	/* ---- FLIS-aware single-layer undo fields ------------------------- */
	/* For undo entries that target a specific FLIS layer (property change,
	 * pixel change, geometry change).  Zero / NULL when the entry was
	 * saved from plain-FITS state. */
	gint                flis_layer_id;     /* item_id of the layer */
	flis_layer_props_t *layer_props;       /* full property snapshot */
	gint                flis_position_x;   /* layer offset at time of save */
	gint                flis_position_y;
	gboolean            flis_has_tint;     /* of a pixel entry: colour pixels remove it */
	double              flis_tint[3];

	/* ---- Layer-mask (LMASK) undo --------------------------------------- */
	/* For undo entries that capture a layer mask (add / remove / move).
	 * lmask_layer_id == FLIS_UNDO_LAYER_NONE when unused. */
	gchar  *lmask_filename;     /* swap file path; NULL for "no mask" state */
	gint    lmask_layer_id;     /* item_id; FLIS_UNDO_LAYER_NONE if unused */
	size_t  lmask_w;
	size_t  lmask_h;
	guint8  lmask_bitpix;
	gboolean lmask_too;         /* of a pixel entry: it puts the layer mask (or none) back too */
	gint64  lmask_next_id;      /* then: the id of the next record when it was stored */
	gint    lmask_dest_layer_id;  /* target for lmask-move undo.  The mask above
	                               * is then the one of the target, */
	historic_lmask_t source_lmask;	/* and this that of lmask_layer_id */
	GArray *copy_masks;	/* of a redo entry: historic_copy_mask_t, NULL if there are none */
	gboolean lmask_active;
	/* Which masks the saved ones are (0: none), for all kinds of entries */
	gint    lmask_item_id;
	gint    pmask_item_id;

	/* ---- Reorder undo (move-up / move-down swap of layer_order) ------- */
	gint    reorder_layer_a_id;
	gint    reorder_layer_a_order;
	gint    reorder_layer_b_id;
	gint    reorder_layer_b_order;

	/* What of the properties and the canvas the operation changed, and so
	 * what is put back: undo_change flags, 0 for all. */
	guint   changes;

	/* ---- Undo entry flavour flags ------------------------------------- */
	gboolean pmask_only;   /* processing-mask-only state (no pixel data) */
	gboolean full_layer;   /* full layer state: pixels + pmask + lmask + props */
	gboolean icc_only;     /* com.uniq->icc_profile + color_managed snapshot
	                          only — no swap files; restore is a single
	                          current_image_set_icc_profile + color_manage
	                          call.  icc_profile (above) holds the snapshot. */
	gboolean icc_was_managed;  /* snapshot of color_managed at save time */
	gboolean icc_recorded;     /* icc_profile / icc_was_managed hold the document's
	                              state (a NULL profile then means "it had none").
	                              FALSE: the entry says nothing about the profile. */
	gboolean converts;         /* of a conversion of all the layers to another profile: */
	cmsUInt32Number icc_intent, icc_flags;	/* for lcms2 */

	/* ---- Canvas dimensions (compound FLIS entries) -------------------- */
	/* Captured by the multi-layer save paths; canvas ops (resize / fit /
	 * rotate) change com.uniq->canvas_w/h alongside layer positions, and
	 * restoring positions onto the post-op canvas would leave the
	 * document internally inconsistent.  0 = not captured. */
	guint flis_canvas_w;
	guint flis_canvas_h;

	/* ---- Compound (multi-layer) undo ---------------------------------- */
	/* Non-NULL only when this entry was saved via undo_save_flis_multi_layer().
	 * When set, the single-layer fields above are unused. */
	historic_layer_entry_t *multi_entries;
	guint                   n_multi_entries;

	/* ---- NDE provenance coupling (sketch §13.3) ----------------------- */
	/* Id of the nde_record captured for the same operation, 0 = none.
	 * Restoring this entry takes the record out of the live history, or puts
	 * it back; counterpart entries pushed to the opposite stack inherit the
	 * id so undo↔redo round-trips stay coupled. */
	gint64 nde_record_id;
	/* Last record id when one undo entry covers a RANGE of consecutive
	 * records (multi-layer ops: layers match, group colour calibration).
	 * 0 = single record.  Undo rewinds live_count to before nde_record_id;
	 * redo advances it to include nde_record_id_last. */
	gint64 nde_record_id_last;
	/* The id the next record was going to have when the state was saved */
	gint64 nde_next_id;
	/* The same of this entry itself, also if it was made by an undo or redo: the
	 * places in it are those before this record */
	gint64 places_before;
	guint unread;	/* how often it could not be put back.  Once: perhaps there was no memory */
	/* Of a redo entry: nde_history_take_back()'s result of the undo */
	guint nde_taken;
	/* The step of a script during which the script saved this entry, or 0
	 * (nde_script_step_number()). */
	gint64 nde_script_step;
	/* Of a redo entry: the script undid it itself during that step, so that the
	 * history does not have it */
	gboolean undone_by_script;
	gboolean moved_copies;	/* redo entry: linked duplicates went with their source */

	/* HISTORY cards of what a script undid in its open step (nde_script_step_swap_cards()) */
	gchar *step_cards;
	/* how many cards of the image are older than the label (nde_image_cards_count()) */
	guint cards_before;
};

/* struct layer, struct image_view, draw_data_t, and struct guiinf have been
 * moved to src/gui/gui_state.h (plan step 1.2).  Only GUI translation units
 * should include that header.  The forward typedef below lets non-GUI code
 * name the type without accessing its fields. */

/* ── Region of interest ──────────────────────────────────────────────────────
 *
 * AN ROI IS A PREVIEW SCOPE, NEVER AN EDIT SCOPE.  It exists to make an
 * expensive computation cheap to preview — historically a single operation
 * (deconvolution), and in due course an NDE replay tail.  Apply is always
 * full-image, and nothing recorded in the edit history is ever region-scoped:
 * every record is a full-image op on one item.  If "apply to this region only"
 * is ever wanted it must arrive as a rectangular PROCESSING MASK derived from
 * the ROI, not as a new kind of record — NDE already records `mask_active` and
 * pins the mask, so that keeps "records are full-image ops, optionally masked"
 * intact.
 *
 * THE ROI IS A RECTANGLE.  `selection` is the whole concept.  There is no
 * region pixel buffer: a cache of one layer's pixels was of no use to a
 * multi-layer replay, which needs only the rectangle and derives its own
 * per-item rects from it, and keeping it in step with gfit was a standing
 * source of staleness bugs.
 *
 * THE ROI IS LAYER-SCOPED, NOT COMPOSITE-SCOPED.  `selection` is in DISPLAY
 * (canvas) coordinates; translate and clip it to the item being processed with
 * flis_display_to_active_layer_rect() (io/image_format_flis.h).  Because gfit
 * IS the active layer, a single-op region preview is already composited live.
 *
 * OUTSIDE THE RECTANGLE, THE VIEWPORT SHOWS THE PRE-OPERATION STATE.  The
 * rectangle marks where the preview differs from the pre-op state, regardless
 * of how those pixels were computed or how long they took.
 *
 * THE HALO EXTENDS THE INPUT, NEVER SHRINKS THE OUTPUT.  Where an op's result
 * at a pixel depends on its neighbours, the INPUT crop is grown by the op's
 * declared halo and exactly the drawn rectangle is written back.  The drawn
 * rectangle is therefore always the updated area, so the existing overlay is
 * correct and there is nothing extra to denote.  (The alternative — shrink the
 * displayed region to an inner "valid" rect and explain it in the UI — was
 * rejected: it puts a permanent explanatory burden in the UI to cover a
 * shortcut.)
 *
 * WHO DECIDES.  generic_image_worker, and only it.  A run is region-scoped iff
 * it is a preview (args->for_preview — for a dialog with no live preview this
 * is the button discriminator, and it is what keeps commands, scripts and
 * replays full-image), a ROI is active, the op descriptor carries
 * OP_ROI_CAPABLE, and the open dialog has declared that op via
 * roi_declare_op() — which is what `operation_supports_roi` holds, and what
 * the overlay colour shows the user.  Both terms are required so the outline
 * cannot promise something the run does not do.
 *
 * `operation_supports_roi` belongs to the OPEN DIALOG, not to the rectangle:
 * clearing the ROI deliberately preserves it.
 */
typedef struct roi {
	rectangle selection;
	gboolean active;
	gboolean operation_supports_roi;
} roi_t;

struct gui_icc {
	cmsHPROFILE monitor;
	cmsHPROFILE soft_proof;
	cmsHTRANSFORM proofing_transform;
	/* The same transform with a float input, used to compose the display
	 * transform into the display LUT at full precision. Built lazily, as it
	 * is only needed when the image and monitor primaries match. */
	cmsHTRANSFORM proofing_lut_transform;
	/* Primaries-only variant, for modes whose stretch has already replaced the
	 * encoding curve but whose chromaticity survives it (linked autostretch).
	 * gamut_transform_tried stops us retrying the build every remap when the
	 * profiles cannot support it. */
	cmsHTRANSFORM gamut_transform;
	gboolean gamut_transform_tried;
	/* Cached state of the "checkgamut" toggle, baked into both display
	 * transforms as cmsFLAGS_GAMUTCHECK when they are built.
	 *
	 * Cached rather than read from the widget because the transform builders
	 * run on worker threads (remap_all_vports() is worker-callable, and the
	 * lazy tile worker reaches build_gamut_transform() via
	 * display_pixel_transform()), and touching GTK off the main thread is the
	 * crash class fixed throughout gui_iface_impl.c.  The usual remedy there —
	 * a synchronous idle round-trip — would deadlock here: the builders run
	 * holding display_transform_mutex, which the main thread may already be
	 * blocked on.
	 *
	 * Written only by on_gamutcheck_toggled(), on the main thread, which
	 * clears the cached transforms in the same breath so the flag and the
	 * transforms built from it cannot diverge.  Zero-initialised to FALSE,
	 * matching the widget's unchecked default and the headless case. */
	gboolean gamut_check;
	cmsUInt32Number proofing_flags;
	gboolean same_primaries;
	gboolean profile_changed;
	guint sh_r;
	guint sh_g;
	guint sh_b;
	guint sh_rgb;
	gboolean iso12646;
};

struct common_icc {
	cmsHPROFILE mono_linear;
	cmsHPROFILE working_standard;
	cmsHPROFILE mono_standard;
	cmsHPROFILE srgb_profile;
	cmsHPROFILE srgb_out;
	cmsHPROFILE working_out;
	cmsHPROFILE mono_out;
	cmsContext context_single;
	cmsContext context_threaded;
	/* This sets BPC for rendering. It is in com. because it
	 * is also used as the processing intent for non-rendering
	 * color transforms. */
	cmsUInt32Number rendering_flags;
	gboolean srgb_hint; // Hint that FITS has been stretched, for use with file/open
};

/* The global data structure of siril core */
struct cominf {
	GResource *resource; // resources
	gboolean headless;		// pure console, no GUI
	gboolean quitting;		// application is shutting down; suppress display refreshes during teardown
	gchar *wd;			// current working directory, where images and sequences are

	preferences pref;		// some variables are stored in settings
	gchar *initfile;		// the path of the init file (stores settings)

	sequence seq;			// currently loaded sequence
	single *uniq;			// currently loaded image, if outside sequence

	gsl_histogram *layers_hist[MAXVPORT]; // current image's histograms
	gsl_histogram *sat_hist;

	// TODO: these three variables could / should be accessed using g_atomic_int_*
	// (this would be a broad but light change with many read / write sites)
	gboolean script;		// script being executed, always TRUE when headless is
	gboolean python_command;	// python is running a Siril command
	gboolean stop_script;		// abort script execution, not just a command

	// com.mutex is a general-purpose lock protecting several unrelated fields that are written from
	// worker threads and read from the main thread (or vice-versa): the log-message ring buffer;
	// gui.hi and gui.lo (snapshot these under the lock in remap_all_vports / make_index_for_current_display);
	// com.selection (all four fields must be updated atomically); com.kernel / com.kernelsize /
	// com.kernelchannels (written by reset_conv_kernel / get_kernel, read by drawing_the_PSF)
	GMutex mutex;

	// env_mutex guards g_setenv() / g_unsetenv() calls; those glib functions are not thread-safe so any
	// thread that modifies the process environment must hold this lock
	GMutex env_mutex;

	// histogram_mutex guards layers_hist[] and sat_hist; held by worker threads that compute
	// histograms and by the main thread when reading them for display
	GMutex histogram_mutex;

	// pref_mutex guards com.pref: generic_image_worker / generic_sequence_worker / generic_mask_worker
	// hold a reader lock for their entire job duration (so all deep com.pref.* reads are implicitly
	// covered); process_set_*() command handlers and Python pref writes hold a writer lock briefly
	// around the actual writes, and the GUI operations in preferences.c hold reader / writer locks as
	// required.
	GRWLock pref_rwlock;

	GThread *python_init_thread;	// python initialization thread, used to monitor startup completion
	GThread *python_thread;		// the thread for the python interpreter
	char python_magic[9];		// magic number for the python interpreter, used to check .pyc compatibility
	gboolean python_script;		// python script being executed
	GThread *script_thread;		// reads a script and executes its commands
	gboolean script_thread_exited;	// boolean set by the script thread when it exits
	GThread *update_scripts_thread;	// thread used to update the scripts repository, so the GUI can wait it

	int max_images;			// max number of image threads used for parallel execution
	int max_thread;			// max total number of threads used for parallel execution
	int fftw_max_thread;		// max number of threads for FFTW execution

	rectangle selection;		// coordinates of the selection rectangle

	// stars_lock guards com.stars (and star_is_seqdata): writer lock when adding, replacing,
	// or freeing the star list; reader lock when iterating or reading star data from any other thread
	GRWLock stars_lock;
	psf_star **stars;		// list of stars detected in the current image
	gboolean star_is_seqdata;	// the only star in stars belongs to seq, don't free it

	double magOffset;		// offset to reduce the real magnitude, single image

	/* all fields below are used by some specific features as a temporary storage */
	GSList *grad_samples;		// list of samples for the background extraction

	/* Multipoint planetary registration (REG_MPP) cached run. Lives from
	 * Analyze success until close_sequence (or app exit). Forward-declared
	 * as void* to avoid pulling registration/mpp.h into siril.h; access via
	 * mpp_get_cached_run() / mpp_set_cached_run() / mpp_clear_cached_run()
	 * declared in registration/mpp.h. The pointer's actual type is
	 * struct mpp_run *. */
	void *mpp_run;

	GSList *found_object;		// list of objects found in the image from catalogues

	struct spcc_data_store spcc_data; // library of SPCC filters, sensors

	sensor_tilt *tilt;		// computed tilt information

	float* kernel;			// float* to hold kernel for new deconvolution process
	unsigned kernelsize;		// Holds size of kernel (kernel is square kernelsize * kernelsize)
	unsigned kernelchannels;	// Holds number of channels for the kernel
	struct common_icc icc;		// Holds common ICC color profile data
	struct gui_icc gui_icc;		// Display ICC profiles (monitor, soft proof); initialized even headlessly
	version_number python_version;	// Holds the python version number
	GSList *children;		// List of children; children->data is of type child_info
	gchar *spcc_remote_catalogue;	// Current mirror for the remote DR3 xp_sampled catalogue (see spcc_probe_mirrors)
	gchar *spcc_remote_catalogue_xpcts;	// Current mirror for the remote DR4 xp_continuous catalogue (NULL if no mirror serves it)

	/* Repository / script state (not display state; lives here, not in guiinfo) */
	GSList *repo_scripts;		// list of scripts from the remote repository
	gboolean script_repo_available;	// remote script repository is reachable
	gboolean spcc_repo_available;	// remote SPCC repository is reachable
};

#ifndef MAIN
extern cominfo com;		// the main data struct
extern fits *gfit;		// currently loaded image
#endif

#endif /*SIRIL */
