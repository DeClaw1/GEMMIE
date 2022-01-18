#ifndef __CONCAT_MACRO__
#define __CONCAT_MACRO__
#if defined( __GFORTRAN__) || defined(_CRAYFTN)
#define PASTE(a) a
#define CONCAT(a,b) PASTE(PASTE(a))b
#else
#define PASTE(a,b) a ## b
#define CONCAT(a,b) PASTE(a,b)
#endif
#endif
