/* 
 * File:   arrayutil_fill_template_on.h
 * Author: kai
 *
 * Created on 18 January 2015, 21:31
 */

#ifdef DATA_TYPE_INT
#    define DATA_TYPE int
#    define ABBR i
#endif

#ifdef DATA_TYPE_DOUBLE
#    define DATA_TYPE double
#    define ABBR d
#endif

#ifdef DATA_TYPE_BOOL
#    define DATA_TYPE bool
#    define ABBR b
#endif

#define CONCAT2x(a,b) a ## _ ## b
#define CONCAT2(a,b) CONCAT2x(a,b)

#define FUNCTION_NAME CONCAT2(arrayutil_fill, ABBR)

