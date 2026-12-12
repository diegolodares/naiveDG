#ifndef _TR7_BINARY_RESULTFILE_H_
#define _TR7_BINARY_RESULTFILE_H_
#pragma once


#include <string>
#include <vector>


#include "tr7/tr7types.h"
#ifndef _MPI
#include <fstream>
#else
#include "tr7/mpi/mpi_process.h"
#endif


//
// Defines the "Binary_resultfile" class, which represents a file to which all MPI processes
// append their results. We restrict what we call the "result" of a MPI process to a
// contiguous array (std::vector, std::array, built-in-array, allocated pointer) of data OF
// A UNIQUE POD TYPE (double, int, float or char). This type is known in the MPI context as
// the "etype". The arrays of results associated to each process can have different sizes
// (but remember that they MUST share the etype). Data is written in binary format, with
// the following structure:
//
//      etype              <end-of-line>   ---> type of the values (char). Can be 'D' (double), 'I' (int), 'F' (float) or 'C' (char)
//      gs                 <end-of-line>   ---> number of processes (== "group_size") (int)
//      nC                 <end-of-line>   ---> number of chapters (int)
//      chapter0           <end-of-line>   ---> first chapter
//      chapter1           <end-of-line>   ---> second chapter
//      ...                                ---> etc.
//      ...
//
// where each chapter is written as:
//
//        N1 N2 N3 ... Np    <end-of-line>  ---> size of the result of each process (int, not separated)
//        nL                 <end-of-line>  ---> number of lines (int), from here until the end of the chapter
//        R1 R2 R3 R4 ... Rp (nothing)      ---> first line: results of each process after the first write-to-file (not separated, each Ri represents an array of size Ni, with values of type etype)
//        R1 R2 R3 R4 ... Rp (nothing)      ---> second line: results of each process after the second write-to-file (not separated)
//        ...                               ---> etc.
//        ...
//
// NOTE: the <end-of-line> character is '\n' (char).
//
// NOTE: if _MPI is not #defined, same rules apply, but for a group_size = 1.
//       In this case, instead of using the MPI-IO library, Binary_resultfile will just
//       hold and use a std::fstream set to write in binary mode.
//
//
// This header also defines the class "Binary_results", that imports a file written by a
// Binary_resultfile (this is a non-MPI class, it doesn't import per process or anything
// like that).
//
//
// NOTE: the main integer type here will be int (instead of std:size_t, the one we would normally use),
//       since it is the natural MPI integer type.
//


#ifdef _MSC_VER
// Visual Studio 2015 does not have the "if constexpr" statement 
#define if_constexpr if
// Visual Studio 2015 does not have a complete support of constexpr (for example, when using <cmath> functions)
#define constexpr_ inline
#else
#define if_constexpr if constexpr
#define constexpr_ constexpr
#endif


namespace tr7
{
    template<typename T = double>
    class Binary_resultfile
    {
        //
        // (see this file's opening comment)
        //

    public:

        using c_etype = T;

#ifdef _MPI
        static constexpr MPI_Datatype etype = get_mpi_type<c_etype>::type;  // the elemental MPI_Datatype we are writing
#endif

        // static check
        static_assert(std::is_same<T, double>::value ||
                      std::is_same<T, int>::value ||
                      std::is_same<T, float>::value ||
                      std::is_same<T, char>::value, "tr7::Binary_resultfile: invalid T template parameter, unsupported etype.");


        Binary_resultfile() = default;

        Binary_resultfile(const std::string &filename_, std::string datarep = "native", std::size_t initial_file_size_bytes = 0u)
        {
            open(filename_, datarep, initial_file_size_bytes);
        }

        Binary_resultfile(const std::string &filename_, std::size_t result_size_chapter0,
                          std::string datarep = "native", std::size_t initial_file_size_bytes = 0u)
        {
            open(filename_, result_size_chapter0, datarep, initial_file_size_bytes);
        }


        void open(std::string filename_, std::string datarep = "native", std::size_t initial_file_size_bytes = 0u)
        {
            if (datarep != "native") {
                std::runtime_error excp("tr7::Binary_resultfile::open: up to now, only \"native\" datarep is supported.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            if (is_open()) {
                std::runtime_error excp("tr7::Binary_resultfile::open: cannot open two files at the same time, close the previous one.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }


            _filename = std::move(filename_);
            _datarep = std::move(datarep);
            _num_chapters = 0;


#ifdef _MPI
            _true_offset_bytes = 0;

            // MPI open:
            // File modes: (apply "bitwise-or" to combine them)
            //     * MPI_MODE_RDONLY-- - read only,
            //     * MPI_MODE_RDWR-- - reading and writing,
            //     * MPI_MODE_WRONLY-- - write only,
            //     * MPI_MODE_CREATE-- - create the file if it does not exist,
            //     * MPI_MODE_EXCL-- - error if creating file that already exists,
            //     * MPI_MODE_DELETE_ON_CLOSE-- - delete file on close,
            //     * MPI_MODE_UNIQUE_OPEN-- - file will not be concurrently opened elsewhere,
            //     * MPI_MODE_SEQUENTIAL-- - file will only be accessed sequentially,
            //     * MPI_MODE_APPEND-- - set initial position of all file pointers to end of file.
            const auto err_open =
                MPI_File_open(MPI_process::get().comm(), _filename.c_str(), MPI_MODE_CREATE | MPI_MODE_WRONLY, MPI_INFO_NULL, &_mpi_fh) != MPI_SUCCESS;

#else
            _bfstream.open(_filename, std::ios_base::out | std::ios_base::binary);
            const auto err_open = !_bfstream.is_open();

#endif

            if (err_open) {
                std::runtime_error excp("tr7::Binary_resultfile::open: cannot open file " + _filename + ".");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            // set preliminary size of the file
            if (initial_file_size_bytes != 0u) {
                filesize(initial_file_size_bytes);
            }

            // write the global header (etype, newline, number of processes, newline)
            write_global_header();

        }

        void open(std::string filename_, std::size_t result_size_chapter0, std::string datarep = "native", std::size_t initial_file_size_bytes = 0u)
        {
            // open file
            open(filename_, datarep, initial_file_size_bytes);

            // start the first chapter
            new_chapter(result_size_chapter0);

        }

        bool is_open() const
        {
#ifdef _MPI
            return _mpi_fh != MPI_FILE_NULL;
#else
            return _bfstream.is_open();
#endif
        }

        void new_chapter(std::size_t result_size)
        {
            if (!is_open()) {
                std::runtime_error excp("tr7::Binary_resultfile::new_chapter: file not open.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            // finalize previous chapter
            if (_num_chapters > 0) {
                finalize_chapter();
            }

            // update the counter of chapters
            ++_num_chapters;
            update_num_chapters();

            // set the new result size and reset the nlines counter
            _result_size_cur = static_cast<int>(result_size);
            _num_lines_cur = 0;

#ifdef _MPI
            // create the array type for the new chapter: a contiguous array of size _result_size_cur
            // with values of type etype
            free_array_type();
            MPI_Type_contiguous(_result_size_cur, etype, &_array_type_cur);
            MPI_Type_commit(&_array_type_cur);

#endif

            // write chapter header
            write_chapter_header();

#ifdef _MPI
            // set the file view to write the results, and calculate some
            // extra necessary quantities
            prepare_for_results();

#endif

        }


        template<typename V,
                 typename std::enable_if_t<!std::is_pointer<V>::value &&
                                            std::is_same<typename V::value_type, c_etype>::value>* = nullptr>
        void operator<<(const V &result_buffer)
        {
            // write a vector of scalar values
            write(&result_buffer[0]);
        }

        template<typename V,
                 typename std::enable_if_t<!std::is_pointer<V>::value &&
                                          std::is_same<typename V::value_type::value_type, c_etype>::value &&
                                          tr7::is_std_array<typename V::value_type>::value>* = nullptr>
        void operator<<(const V &result_buffer)
        {
            // write a vector of std::arrays
            write(&(result_buffer[0][0]));
        }

        template<typename V,
                 typename std::enable_if_t<!std::is_pointer<V>::value &&
                                          std::is_convertible<typename V::value_type, typename std::array<c_etype, V::value_type::size>>::value>* = nullptr>
        void operator<<(const V &result_buffer)
       {
           // write a vector of array types (which must define a member typedef "size")
           write(&(result_buffer[0][0]));
       }


        void write(const void *result_buffer)
        {
            if (!is_open()) {
                std::runtime_error excp("tr7::Binary_resultfile::write: file not open.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

#ifdef _MPI
            // write the array of results
            MPI_File_write_at_all(_mpi_fh, _inner_offset_etypes, result_buffer, 1, _array_type_cur, MPI_STATUS_IGNORE);

            // increment the offsets
            _inner_offset_etypes += _line_length_etypes;
            _true_offset_bytes += _line_length_bytes;

#else
            _bfstream.write(reinterpret_cast<char *>(const_cast<void *>(result_buffer)), _result_size_cur * sizeof(c_etype));
#endif

            // increment the nlines counter
            ++_num_lines_cur;

        }

        void flush()
        {
            //
            // Flushes all writes to the actual file ("storage device"). With _MPI, one
            // should place a barrier after finishing flushing the files we're writing.
            //

            if (!is_open()) {
                return;
            }

            unsafe_flush();

#ifdef _MPI
            MPI_process::get().barrier();
#endif
        }

        void unsafe_flush()
        {
            //
            // Flushes all writes to the actual file ("storage device"). With _MPI, one
            // should place a barrier after finishing flushing the files we're writing
            // (see flush member function). Call this function if you are going to keep
            // flushing other files, and place a barrier at the end of all the flushes.
            //

            if (!is_open()) {
                return;
            }

            // update the chapter's header so that its num_lines can be read after the flush.
            update_current_num_lines();

#ifdef _MPI
            // return to the results file view, since update_current_num_lines changed it
            static constexpr MPI_Datatype filetype = etype;
            MPI_File_set_view(_mpi_fh, _begin_results_offset_bytes, etype, filetype, _datarep.c_str(), MPI_INFO_NULL);

            // flush
            MPI_File_sync(_mpi_fh);

#else
            _bfstream << std::flush;
#endif

        }


        void close() { close_impl(); }


        std::size_t filesize() const
        {
            //
            // Returns filesize in bytes
            //

            if (is_open()) {
#ifdef _MPI
                MPI_Offset size_bytes;
                MPI_File_get_size(_mpi_fh, &size_bytes);

#else
                const auto pos_current = _bfstream.tellp();
                _bfstream.seekp(0, std::ios_base::end);
                const auto size_bytes = _bfstream.tellp();
                _bfstream.seekp(pos_current);
#endif
                return static_cast<std::size_t>(size_bytes);

            }
        }

        void filesize(std::size_t size_bytes)
        {
            //
            // Sets filesize in bytes
            //

            if (is_open()) {
#ifdef _MPI
                MPI_File_set_size(_mpi_fh, static_cast<int>(size_bytes));
#else
                const auto pos_current = _bfstream.tellp();
                if (size_bytes > static_cast<std::size_t>(pos_current)) {
                    _bfstream.seekp(size_bytes - 1);
                    _bfstream.seekp(pos_current);
                }
                else if (size_bytes != 0) {
                    _bfstream.seekp(size_bytes - 1);
                }
                else {
                    _bfstream.seekp(size_bytes);
                }
#endif
            }
        }


        const std::string& filename() const { return _filename; }
        const int& result_size() const { return _result_size_cur; }
        const int& num_chapters() const { return  _num_chapters; }


        ~Binary_resultfile() { close(); }


        static std::size_t header_size_bytes()
        {
            // returns the size in bytes of the global header + the first chapter's header

            std::size_t size_bytes = 0u;

            size_bytes += sizeof(char);                                  // etype
            size_bytes += sizeof(char);                                  // \n
            size_bytes += sizeof(int);                                   // group size
            size_bytes += sizeof(char);                                  // \n
            size_bytes += sizeof(int);                                   // number of chapters
            size_bytes += sizeof(char);                                  // \n
            size_bytes += sizeof(int)
#ifdef _MPI
                * MPI_process::get().group_size(); // size of result per process
#else
                ;
#endif
            size_bytes += sizeof(char);                                  // \n
            size_bytes += sizeof(int);                                   // number of writes
            size_bytes += sizeof(char);                                  // \n

            return size_bytes;

        }


    private:

#ifdef _MPI
        MPI_File _mpi_fh{ MPI_FILE_NULL };                 // MPI file pointer

        MPI_Datatype _array_type_cur{ MPI_DATATYPE_NULL }; // the MPI_Datatype that represents a contiguous array of etypes and size _result_size_cur

        int _true_offset_bytes;                            // counter for the file offset (in bytes) with respect to the beginning of file, gets updated after each write
        int _inner_offset_etypes;                          // counter for the file offset with respect to the last set file view (in etypes), gets updated after each write
        int _line_length_bytes;                            // length of a line of results, in bytes
        int _line_length_etypes;                           // length of a line of results, in etypes
        int _begin_results_offset_bytes;                   // offset (of the process) at which we start writing the "results" part of the current chapter

#else
        mutable std::fstream _bfstream;                    // output filestream in binary mode (non-MPI mode)

#endif

        std::string _filename;                             // name of the file

        std::string _datarep;                              // data representation: "native" (default, data exactly as in memory, normally 'ieee-le') ||
                                                           // "internal" (defined by the MPI implementation) || "external32" (big-endian IEEE == 'ieee-be')

        int _result_size_cur;                              // the size of the array the process will write for the current chapter

        int _num_chapters;                                 // number of chapters
        int _num_lines_cur;                                // counts the number of lines of the current chapter
        int _cur_chapter_nlines_offset_bytes;              // position of the "NL" integer that we write in each chapter header, equal to the number of lines of the chapter


        void close_impl()
        {
            if (is_open()) {
                // finalize the chapter
                finalize_chapter();

#ifdef _MPI
                // free our array type and close the file
                free_array_type();
                MPI_File_close(&_mpi_fh);
                _mpi_fh = MPI_FILE_NULL;

#else
                _bfstream.close();

#endif

            }

        }

        void write_newline_character()
        {
            static constexpr char nl = '\n';

#ifdef _MPI
            // set view to write a char. The master process writes it
            MPI_File_set_view(_mpi_fh, _true_offset_bytes, MPI_CHAR, MPI_CHAR, _datarep.c_str(), MPI_INFO_NULL);
            if (MPI_process::get().master()) {
                MPI_File_write_at(_mpi_fh, 0, &nl, 1, MPI_CHAR, MPI_STATUS_IGNORE);
            }
            _true_offset_bytes += sizeof(char);

#else
            _bfstream.put(nl);

#endif

        }

        void write_global_header()
        {

#ifdef _MSC_VER
            // disable Visual Studio 2015 useless warning "conditional expression is constant", since this compiler does not support "if constexpr"
#pragma warning(push)
#pragma warning(disable : 4127)
#endif

#ifdef _MPI
            const auto &p = MPI_process::get();

            // set the view to write the global header's first line (etype).
            // The master process writes it
            MPI_File_set_view(_mpi_fh, _true_offset_bytes, MPI_CHAR, MPI_CHAR, _datarep.c_str(), MPI_INFO_NULL);
            if (p.master()) {
                char t;

                // with OpenMPI we cannot use a switch here (Windows-MPI and Intel-MPI do admit it)
                if_constexpr (etype == MPI_DOUBLE) {
                    t = 'D';
                }
                else if (etype == MPI_INT) {
                    t = 'I';
                }
                else if (etype == MPI_FLOAT) {
                    t = 'F';
                }
                else if (etype == MPI_CHAR) {
                    t = 'C';
                }
                else {
                    std::runtime_error excp("tr7::Binary_resultfile::write_global_header: unsupported etype.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }

                MPI_File_write_at(_mpi_fh, 0, &t, 1, MPI_CHAR, MPI_STATUS_IGNORE);
            }
            _true_offset_bytes += sizeof(char);
            write_newline_character();


            // set the view for the global header's second line (number of processes).
            // The master process writes it.
            MPI_File_set_view(_mpi_fh, _true_offset_bytes, MPI_INT, MPI_INT, _datarep.c_str(), MPI_INFO_NULL);
            if (p.master()) {
                MPI_File_write_at(_mpi_fh, 0, &p.group_size(), 1, MPI_INT, MPI_STATUS_IGNORE);
            }
            _true_offset_bytes += sizeof(int);
            write_newline_character();

            // increment the true offset: this leaves a space for an int to write the
            // number of chapters. We'll call update_num_chapters() afterwards.
            _true_offset_bytes += sizeof(int);

#else
            // write the global header's first line (etype)
            if_constexpr (std::is_same<c_etype, double>::value) {
                _bfstream.put('D');
            }
            else if (std::is_same<c_etype, int>::value) {
                _bfstream.put('I');
            }
            else if (std::is_same<c_etype, float>::value) {
                _bfstream.put('F');
            }
            else if (std::is_same<c_etype, char>::value) {
                _bfstream.put('C');
            }
            else {
                std::runtime_error excp("tr7::Binary_resultfile::write_global_header: unsupported etype.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }
            write_newline_character();

            // write the global header's second line (number of processes).
            {
                int num_processes = 1;
                _bfstream.write(reinterpret_cast<char *>(&num_processes), sizeof(int));
            }
            write_newline_character();

            // leave space for an extra int to write the number of chapters
            _bfstream.seekp(sizeof(int), std::ios_base::cur);

#endif

            // newline after the number of chapters (which has not been written yet)
            write_newline_character();


#ifdef _MSC_VER
            // disable Visual Studio 2015 useless warning "conditional expression is constant", since this compiler does not support "if constexpr"
#pragma warning(pop)
#endif

        }

        void update_num_chapters()
        {
            //
            // update current num lines: BEWARE, with _MPI, this function changes
            // the file view.
            //


            // set the view for the file's third line (number of chapters).
            static constexpr auto third_line_offset_bytes = sizeof(char) + // etype
                sizeof(char) + // \n
                sizeof(int) +  // group size
                sizeof(char);  // \n

#ifdef _MPI
            // the master process writes the number of chapters.
            MPI_File_set_view(_mpi_fh, third_line_offset_bytes, MPI_INT, MPI_INT, _datarep.c_str(), MPI_INFO_NULL);
            if (MPI_process::get().master()) {
                MPI_File_write_at(_mpi_fh, 0, &_num_chapters, 1, MPI_INT, MPI_STATUS_IGNORE);
            }

#else
            const auto pos_current = _bfstream.tellp();
            _bfstream.seekp(third_line_offset_bytes);
            _bfstream.write(reinterpret_cast<char *>(&_num_chapters), sizeof(int));
            _bfstream.seekp(pos_current);

#endif

        }

        void write_chapter_header()
        {
#ifdef _MPI
            const auto &p = MPI_process::get();

            // set the view to write the chapter header's first line (size of result array per process)
            MPI_File_set_view(_mpi_fh, _true_offset_bytes + p.rank() * sizeof(int), MPI_INT, MPI_INT, _datarep.c_str(), MPI_INFO_NULL);
            MPI_File_write_at_all(_mpi_fh, 0, &_result_size_cur, 1, MPI_INT, MPI_STATUS_IGNORE);
            _true_offset_bytes += p.group_size() * sizeof(int);
            write_newline_character();

            // leave an int space for the chapter header's second line (number of lines). The master
            // process does it
            _cur_chapter_nlines_offset_bytes = _true_offset_bytes;
            _true_offset_bytes += sizeof(int);

#else
            // chapter header's first line (size of result array)
            _bfstream.write(reinterpret_cast<char *>(&_result_size_cur), sizeof(int));
            write_newline_character();

            // leave an int space for the chapter header's second line (number of lines)
            _cur_chapter_nlines_offset_bytes = static_cast<int>(_bfstream.tellp());
            _bfstream.seekp(sizeof(int), std::ios_base::cur);

#endif

            // newline after the number of lines (which has not been written yet)
            write_newline_character();

        }

        void update_current_num_lines()
        {
            //
            // update current num lines: BEWARE, with _MPI, this function changes
            // the file view.
            //

#ifdef _MPI
            // the master process does it
            MPI_File_set_view(_mpi_fh, _cur_chapter_nlines_offset_bytes, MPI_INT, MPI_INT, _datarep.c_str(), MPI_INFO_NULL);
            if (MPI_process::get().master()) {
                MPI_File_write_at(_mpi_fh, 0, &_num_lines_cur, 1, MPI_INT, MPI_STATUS_IGNORE);
            }

#else
            const auto pos_current = _bfstream.tellp();
            _bfstream.seekp(_cur_chapter_nlines_offset_bytes);
            _bfstream.write(reinterpret_cast<char *>(&_num_lines_cur), sizeof(int));
            _bfstream.seekp(pos_current);

#endif

        }

        void finalize_chapter()
        {
            // write the previous chapter's number of lines and end it with a newline character.
            update_current_num_lines();
            write_newline_character();

        }


#ifdef _MPI
        void prepare_for_results()
        {
            const auto &p = MPI_process::get();

            // we have to calculate the displacement: the displ for a given process is given
            // by the sum of result_size for all the processes that come before it (== the
            // ones of lesser rank). Hence, the master process has zero displacement
            int displ_etypes;
            MPI_Scan(&_result_size_cur, &displ_etypes, MPI_SUM, p.comm());
            displ_etypes -= _result_size_cur; // (MPI_Scan also adds the value of the current process)
            const int displ_bytes = displ_etypes * sizeof(c_etype);


            // get the line length: equal to the sum of result_size over all of the processes
            MPI_Allreduce(&_result_size_cur, &_line_length_etypes, MPI_SUM, p.comm());
            _line_length_bytes = _line_length_etypes * sizeof(c_etype);


            static constexpr MPI_Datatype filetype = etype; // we coose a filetype equivalent to the etype. There are 2 ways of expressing the
                                                            // displacement of each process with respect to the master process' one (wich is 0),
                                                            // either through the 'displs' argument of MPI_File_set_view or through the 'filetype'
                                                            // argument. We choose the former since it is clearer. To use the 'filetype' argument,
                                                            // one should define & commit it as a different MPI_Datatype for each process. This MPI_Datatype
                                                            // should have "holes" (one can do this for example by defining a MPI_Type_indexed
                                                            // datatype) expressing the displacement with respect to the master process.
                                                            // Example:
                                                            //    int nblocks = 1;
                                                            //    int blocklengths[1] = { 3 };  // result_size is = 3 for this process
                                                            //    int displacements[1] = { 2 }; // two holes before it (for example, if this process is rank1 and result_size_rank0 = 2)
                                                            //    MPI_Type_indexed(nblocks,
                                                            //        blocklengths,
                                                            //        displacements,
                                                            //        etype,
                                                            //        &filetype);
                                                            //    MPI_Type_commit(&filetype); // remember to free it at the end!!

            _begin_results_offset_bytes = _true_offset_bytes + displ_bytes; // save the offset at which the results begin (to be used in possible flush() calls)

            MPI_File_set_view(_mpi_fh, _begin_results_offset_bytes, etype, filetype, _datarep.c_str(), MPI_INFO_NULL);


            _inner_offset_etypes = 0; // all consecutive "writes_at" we do after setting a view must be
                                      // done at this inner offset (which is calculated with respect to the last set view, and should be
                                      // incremented after each write). Another alternative would be to call prepare_for_results after each
                                      // write, and always perform the "writes_at" with offset 0 (supposing that _true_offset_bytes
                                      // is correctly updated after each write)

        }

        void free_array_type()
        {
            if (_array_type_cur != MPI_DATATYPE_NULL) {
                MPI_Type_free(&_array_type_cur);
                _array_type_cur = MPI_DATATYPE_NULL;
            }
        }

#endif


    };


    template<typename T = double>
    class Binary_results
    {
        //
        // Contains the results of reading a Binary_resultfile.
        // Binary_results holds a vector with components "chapter_0",
        // "chapter_1", etc., where each chapter is a vector with
        // components "line_0", "line_1", etc., and each line is a vector
        // with components "process_0", "process_1", etc., each of them
        // being a vector with the results that were written by each
        // process.
        //
        // Results can be accessed using operator()(chapter, line, process),
        // operator()(line, process) (accesses chapter 0) or
        // operator()(process) (accesses line 0 of chapter 0). All accessors
        // are const members.
        //
        // NOTE: we use the word "wtick" ("write tick", zero-based) to refer to a
        //       "global line", i.e., if chapter0 has 2 lines, then wtick = 2 would
        //       represent the first line of chapter1. wticks support negative indexing,
        //       so wtick = -1 would yield the last global line, wtick = -2 the one before
        //       it, etc. Chapters, lines and processes DON'T support negative indexing.
        //
        // NOTE: it can read with 2 modes: "all" (import the whole file) or "tail"
        //       (imports only the last written line, so the object will store just one
        //       chapter with one line).
        //

    public:

        using c_etype = T;
        using wtick_type = std::ptrdiff_t;

        using result_type = std::vector<c_etype>;
        using line_type = std::vector<result_type>;
        using chapter_type = std::vector<line_type>;
        using storage_type = std::vector<chapter_type>;


        enum class mode
        {
            all,
            tail
        };


        // ctors
        Binary_results() = default;

        explicit Binary_results(const std::string &filename, mode m = mode::all)
        {
            read(filename, m);
        }


        // read file
        void read(const std::string &filename, mode m = mode::all)
        {
            read_impl(filename, m);
        }


        // query filename, group_size, num_chapters, num_lines of a chapter, result_size of a chapter, results are empty
        constexpr const std::string& filename() const
        {
            return _filename;
        }

        constexpr const int& group_size() const
        {
            return _group_size;
        }

        constexpr std::size_t num_chapters() const
        {
            return s.size();
        }

        constexpr std::size_t num_lines(std::size_t chapter) const
        {
            return s.at(chapter).size();
        }

        constexpr_ std::size_t num_wticks() const
        {
            // wtick == global line, so add up all lines of all chapters
            return std::accumulate(s.cbegin(), s.cend(), std::size_t{ 0u }, [](std::size_t accum, const chapter_type &chap) { return accum + chap.size(); });
        }

        constexpr_ std::size_t result_size(std::size_t chapter) const
        {
            const auto &chap = s.at(chapter);
            if (chap.size() != 0u) {
                const auto &line0 = chap.front();
                return std::accumulate(line0.cbegin(), line0.cend(), static_cast<std::size_t>(0u),
                    [](std::size_t accum, const result_type &r) { return accum + r.size(); });
            }
            else {
                return 0u;
            }
        }

        bool empty() const { return s.empty(); }


        // const accessors
        constexpr const result_type& operator()(std::size_t chapter, std::size_t line, std::size_t process) const
        {
            return s.at(chapter).at(line).at(process);
        }

        constexpr const result_type& operator()(std::size_t line, std::size_t process) const
        {
            return s.at(0u).at(line).at(process);
        }

        constexpr const result_type& operator()(std::size_t process) const
        {
            return s.at(0u).at(0u).at(process);
        }


        //// non-const accessors --> DISCARDED
        //template<typename... Args>
        //result_type& operator()(Args&&... args)
        //{
        //    return const_cast<result_type &>(static_cast<const Binary_results *>(this)->operator()(std::forward<Args>(args)...));
        //}


        // query location in file ("location" == [chapter, line])
        std::pair<std::size_t, std::size_t> wtick2loc(wtick_type wtick) const
        {
            //
            // Returns the location (as a pair [chapter, line]) of the queried wtick.
            // Wticks can be negative, -1 refers to the last written one, -2 to the
            // one before it, etc. Will return the last written line and its chapter
            // if the input wtick is invalid (for example, too big, or too negative,
            // etc), and an invalid chapter and line
            // (std::numeric_limits<std::size_t>::max()) if the file is empty.
            //

            auto nc = num_chapters();

            if (wtick != -1) {
                if (wtick < 0) {
                    // convert from negative indexing to standard, zero-based indexing
                    wtick += num_wticks();
                }
                if (wtick >= 0) {
                    const auto wtick_positive = static_cast<std::size_t>(wtick);
                    std::size_t pos = 0u;
                    for (auto chapcount = 0u; chapcount < nc; ++chapcount) {
                        const auto nl = num_lines(chapcount);

                        if (pos + nl > wtick_positive) {
                            return std::make_pair(chapcount, wtick_positive - pos);
                        }
                        else {
                            pos += nl;
                        }

                    }
                }

            }

            // (wtick = -1 || invalid wtick), so try to get the last
            // written line and its chapter
            if (nc != 0u) {
                while (nc) {
                    --nc;
                    const auto nl = num_lines(nc);
                    if (nl != 0u) {
                        return std::make_pair(nc, nl - 1);
                    }
                }
            }

            // the file is empty, return an invalid chapter and invalid line
            return std::make_pair(std::numeric_limits<std::size_t>::max(), std::numeric_limits<std::size_t>::max());

        }

        wtick_type loc2wtick(std::size_t chapter, std::size_t line) const
        {
            //
            // Returns the wtick that corresponds to the given [chapter, line]. Will
            // return the last wtick of the file if the inputs are invalid (too big,
            // etc), and an invalid wtick (std::numeric_limits<wtick_type>::max()) 
            // if the file is empty.
            //

            const auto nc = std::min(chapter + 1, num_chapters());

            wtick_type wtick{ 0 };
            for (auto chapcount = 0u; chapcount < nc; ++chapcount) {
                const auto nl = num_lines(chapcount);

                if (chapcount != chapter) {
                    wtick += nl;
                }
                else if (line < nl) {
                    return wtick += line;
                }

            }

            // the input chapter and line are invalid, try to 
            // return the last wtick
            const auto nwt = num_wticks();
            if (nwt != 0u) {
                return wtick_type{ nwt - 1 };
            }
           
            // return an invalid wtick, since the file is empty
            return std::numeric_limits<wtick_type>::max();

        }


    private:

        int _group_size;
        std::string _filename;
        storage_type s;


        void read_impl(const std::string &filename, mode m)
        {
            // fetch file
            std::ifstream input(filename, std::ios_base::binary);
            if (!input.is_open()) {
                std::runtime_error excp("naiveDG::Binary_results::read_impl: cannot open file " + filename + '.');
                std::cerr << excp.what() << std::endl;
                throw excp;
            }


            // read first line to get the elemental type of the results
            char res_etype;
            input.read(&res_etype, 1);
            input.seekg(1, std::ios_base::cur); // newline

            // read the second line to get the number of processes
            int group_size;
            input.read(reinterpret_cast<char *>(&group_size), sizeof(int));
            input.seekg(1, std::ios_base::cur); // newline

            // read the third line to get the number of chapters
            int num_chapters;
            input.read(reinterpret_cast<char *>(&num_chapters), sizeof(int));
            input.seekg(1, std::ios_base::cur); // newline

            // read the results
            switch (res_etype) {
            case 'D':
                s = read_results<double>(input, num_chapters, group_size, m);
                break;

            case 'F':
                s = read_results<float>(input, num_chapters, group_size, m);
                break;

            case 'I':
                s = read_results<int>(input, num_chapters, group_size, m);
                break;

            case 'C':
                s = read_results<char>(input, num_chapters, group_size, m);
                break;

            default:
                std::runtime_error excp("tr7::Binary_resultfile_reader: undefined etype.");
                std::cerr << excp.what() << std::endl;
                throw excp;

            }

            // store filename and number of processes
            _filename = filename;
            _group_size = group_size;

        }


        template<typename R>
        static storage_type read_results(std::istream &input, int num_chapters, int group_size, mode m) noexcept(false)
        {
            if (m == mode::all) {
                // "all" mode, import the complete file

                storage_type ret(num_chapters);

                for (auto &&chapter : ret) {
                    chapter = read_chapter<R>(input, group_size);

                }

                return ret;


            }
            else if (m == mode::tail) {
                // "tail" mode, import the last written line

                // goto the last chapter that has more than 0 lines
                auto skip = num_chapters - 1;
                const auto begin_results_offset = input.tellg();

                search_tail_chapter:
                    for (auto c = 0; c < skip; ++c) {
                        skip_chapter<R>(input, group_size);
                    }

                    // characterize tail chapter
#ifdef _MSC_VER
                    std::vector<int> result_size_per_process;
                    int num_lines;
                    std::tie(result_size_per_process, num_lines)
#else
                    const auto [result_size_per_process, num_lines]
#endif
                        = characterize_chapter(input, group_size);

                    // it should have more than 0 lines
                    if (num_lines > 0) {
                        // goto last line
                        const auto total_result_size = std::accumulate(result_size_per_process.cbegin(), result_size_per_process.cend(), 0);
                        skip_n_lines<R>(num_lines - 1, input, total_result_size);

                        // read last line
                        storage_type ret{ chapter_type(1) };
                        ret.front().front() = read_line<R>(input, group_size, result_size_per_process);

                        return ret;

                    }
                    else if (skip > 0) {
                        // reset, but skipping one less chapter than before
                        --skip;
                        input.seekg(begin_results_offset);

                        goto search_tail_chapter;

                    }
                    else {
                        std::runtime_error excp("tr7::Binary_resultfile::read_results: there are no written lines, cannot access with mode = tail.");
                        std::cerr << excp.what() << std::endl;
                        throw excp;
                    }


            }
            else {
                std::runtime_error excp("tr7::Binary_resultfile::read_results: unknown mode.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }


        }

        static std::tuple<std::vector<int>, int> characterize_chapter(std::istream &input, int group_size)
        {
            // read chapter's first line to get the size of the results per process (constant across the chapter)
            std::vector<int> result_size_per_process(group_size);
            input.read(reinterpret_cast<char *>(&result_size_per_process[0]), result_size_per_process.size() * sizeof(int));
            input.seekg(1, std::ios::cur); // newline

            // read chapter's second line to get the number of write-to-file operations (number of lines)
            int num_lines;
            input.read(reinterpret_cast<char *>(&num_lines), sizeof(int));
            input.seekg(1, std::ios::cur); // newline

            return std::make_tuple(result_size_per_process, num_lines);

        }

        template<typename R>
        static chapter_type read_chapter(std::istream &input, int group_size)
        {
            // read chapter's first line to get the size of the results per process (constant across the chapter)
#ifdef _MSC_VER
            std::vector<int> result_size_per_process;
            int num_lines;
            std::tie(result_size_per_process, num_lines)
#else
            const auto [result_size_per_process, num_lines]
#endif
                = characterize_chapter(input, group_size);

            // read the lines (all of them have the same length)
            chapter_type chapter(num_lines);
            for (auto &&line : chapter) {
                line = read_line<R>(input, group_size, result_size_per_process);
            }

            // consume a newline to end the chapter
            input.seekg(1, std::ios_base::cur);

            return chapter;

        }

        template<typename R>
        static line_type read_line(std::istream &input, int group_size, const std::vector<int> &result_size_per_process)
        {
            line_type line(group_size);

            // read the processes' results and convert to our c_etype
            auto sizes = result_size_per_process.cbegin();
            for (auto &&process : line) {

                if_constexpr (std::is_same<R, c_etype>::value) {
                    process.resize(*sizes++);
                    input.read(reinterpret_cast<char *>(&process[0]), process.size() * sizeof(c_etype));

                }
                else {
                    std::vector<R> original_process_results(*sizes++);
                    input.read(reinterpret_cast<char *>(&original_process_results[0]), original_process_results.size() * sizeof(R));

                    process.assign(original_process_results.cbegin(), original_process_results.cend());

                }

            }

            return line;

        }


        template<typename R>
        static void skip_chapter(std::istream &input, int group_size)
        {
            // characterize it to know how many offsets we have to seek
#ifdef _MSC_VER
            std::vector<int> result_size_per_process;
            int num_lines;
            std::tie(result_size_per_process, num_lines)
#else
            const auto [result_size_per_process, num_lines]
#endif
                = characterize_chapter(input, group_size);

            // skip all the chapter's lines
            const auto total_result_size = std::accumulate(result_size_per_process.cbegin(), result_size_per_process.cend(), 0);
            skip_n_lines<R>(num_lines, input, total_result_size);

            // consume a newline to end the chapter
            input.seekg(1, std::ios_base::cur);

        }

        template<typename R>
        static void skip_line(std::istream &input, int total_result_size)
        {
            skip_n_lines<R>(1, input, total_result_size);
        }

        template<typename R>
        static void skip_n_lines(int num_lines_to_skip, std::istream &input, int total_result_size)
        {
            input.seekg(num_lines_to_skip * total_result_size * sizeof(R), std::ios_base::cur);
        }


    };


}


// macro cleanup
#undef if_constexpr
#undef constexpr_


#endif

