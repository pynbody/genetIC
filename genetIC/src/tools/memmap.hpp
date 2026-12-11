//
// A simple memmap-enabling class, used in preference to boost because the latter requires building.
//

#ifndef IC_MEMMAP_HPP
#define IC_MEMMAP_HPP

#include <sys/mman.h>
#include <string>
#include <fcntl.h>
#include <errno.h>
#include <string.h>
#include <unistd.h>
#include <iostream>

namespace tools {

  class MemMapFileWriter;

  /*! \class MemMapRegion
      \brief Class to interface with a memory block describing some section of data from a potentially large file.
  */
  template<typename DataType>
  class MemMapRegion {
  protected:
    char *addr_aligned; //!< Address for the start of the current page
    DataType *addr; //!< Address for data to be written to in the memory map
    size_t size_bytes; //!< Size in bytes of the data to be written, plus any data since the start of the current page
    std::vector<std::function<void()>> onEndCallbacks; //!< A callback for when the

    /*! \brief Define a MemMapRegion for a given file descriptor, write location, and number of elements to be written
    \param fd - file descriptor (-1 for errors)
    \param file_offset - current write location in the file
    \param n_elements - number of elements of type DataType to be written
    */
    MemMapRegion(int fd, size_t file_offset, size_t n_elements) {
      size_bytes = n_elements*sizeof(DataType);

      ::ftruncate(fd, file_offset+size_bytes);
      ::lseek(fd, file_offset+size_bytes, SEEK_SET);

      size_t npage_offset = file_offset/::getpagesize(); // Number of full pages written at the current write position
      size_t aligned_offset = npage_offset*::getpagesize(); // Beginning of page that the current write position is on
      size_t byte_page_offset = file_offset-aligned_offset; // Distance from the beginning of the current page

      size_bytes+=byte_page_offset;

      addr_aligned = static_cast<char*>(::mmap(nullptr, size_bytes, PROT_WRITE,
          MAP_SHARED, fd, aligned_offset));

      if(addr_aligned==MAP_FAILED)
        throw std::runtime_error("Failed to create a mem-map for output (reason: "+std::string(::strerror(errno))+")");

      addr = reinterpret_cast<DataType*>(&addr_aligned[byte_page_offset]);

    }

    friend class MemMapFileWriter;

  public:
     //! Destructor - exit with an error if we detect something has gone wrong deleting the memory map
    ~MemMapRegion() {
      if (addr_aligned != nullptr) {
        msync(addr_aligned, size_bytes, MS_ASYNC);
        if(munmap(addr_aligned, size_bytes)!=0) {
          // This probably indicates something has gone catastrophically wrong...
          logging::entry(logging::level::warning) << "ERROR: Failed to delete the mem-map (reason: " << ::strerror(errno) << ")" << std::endl;
          exit(1);
        }
        for(auto f: onEndCallbacks) {
           f();
         }
      }
    }

    //! Disallow copying of the MemMapRegion object (to avoid two of them writing to the same block at the same time)
    MemMapRegion(const MemMapRegion & copy) = delete;

    //! Moves a memory map to a new variable
    MemMapRegion(MemMapRegion && move) {
      (*this)=std::move(move);
    }

    //! Sets a callback function for when this memmap is being deconstructed
    void onFinish(const std::function<void()> & f) {
      this->onEndCallbacks.emplace_back(std::move(f));
    }

    //! Returns the data at offset from the current read/write location
    DataType & operator[](size_t offset) {
      return addr[offset];
    }

    //! Copy the data from another MemMapRegion and disable the old one
    MemMapRegion & operator=(MemMapRegion && move) noexcept {
      this->addr = move.addr;
      this->addr_aligned = move.addr_aligned;
      this->size_bytes = move.size_bytes;
      this->onEndCallbacks = std::move(move.onEndCallbacks);
      move.addr = nullptr;
      move.addr_aligned = nullptr;
      return (*this);
    }
  };


  /*!
   \class MemMapFileWriter
   \brief A class that helps to write files with portions of them mem-mapped (particularly helpful for parallel writing)

   It operates on a mixed model where you can sequentially write individual bits of data to the file (using the
   write method), but also get a pointer to the mem-map when convenient (using the getMemMap method).


  */
  class MemMapFileWriter {
  protected:
    int fd; //!< File descriptor (ie, state of the file opened). Defaults to -1 (indicating error)
    size_t offset; //!< Current write location in the file.

  public:
    //! Default constructor
    MemMapFileWriter() {
      this->fd = -1;
    }

    //! Disallow copy constructors
    MemMapFileWriter(const MemMapFileWriter & copy) = delete;

    //! Move constructor
    MemMapFileWriter(MemMapFileWriter && move) {
      (*this)=std::move(move);
    }

    //! Move semantics: copies the state into this writer, and disables the original writer
    MemMapFileWriter & operator=(MemMapFileWriter &&move) {
      fd = move.fd;
      offset = move.offset;
      move.fd = -1;
      return (*this);
    }

    //! Construct a MemMapFileWriter for a file with given name
    MemMapFileWriter(std::string filename)  {
      // Open file in read/write mode, creating it if it doesn't already exist
      fd = ::open(filename.c_str(), O_RDWR | O_CREAT, (mode_t)0666);
      if(fd==-1)
        throw std::runtime_error("Failed to open file (reason: "+std::string(::strerror(errno))+")");
      ::ftruncate(fd, 0);
      offset = 0;
    }

    //! Destructor. Closes the file (if open)
    ~MemMapFileWriter() {

      if(fd!=-1)
        close(fd);
    }

    //! Returns the Fortran record marker for a field of the given size in bytes, warning if it does not fit
    static int getFortranFieldSize(size_t fieldSize) {
      if(fieldSize>std::numeric_limits<int>::max()) {
        logging::entry(logging::warning) << "One of the output Fortran fields is too large for the file format." << std::endl;
        logging::entry(logging::warning) << "Writing will proceed, but the resulting file may appear corrupt" << std::endl;
        logging::entry(logging::warning) << "Try using gadget_num_files <n> to split your output into multiple files or try using a larger number of files <n>." << std::endl;
        return std::numeric_limits<int>::max(); // unclear what else to do
      }
      return int(fieldSize);
    }

    //! Write a single item to the file at the current write location
    template<typename DataType>
    void write(const DataType & data) {
      ::write(fd, &data, sizeof(data));
      offset+=sizeof(data);
    }

    //! Write a single item to the file, using Fortran-style size blocks
    template<typename DataType>
    void writeFortran(const DataType &data) {
      constexpr int fortranFieldSize = sizeof(DataType);
      write(fortranFieldSize);
      write(data);
      write(fortranFieldSize);
    }

    //! Write an array of n_elements items to the file, using Fortran-style size blocks
    template<typename DataType>
    void writeFortran(const DataType *data, size_t n_elements) {
      size_t fieldSize = n_elements*sizeof(DataType);
      int fortranFieldSize = getFortranFieldSize(fieldSize);
      write(fortranFieldSize);
      if(::write(fd, data, fieldSize)!=ssize_t(fieldSize))
        throw std::runtime_error("Failed to write to file (reason: "+std::string(::strerror(errno))+")");
      offset+=fieldSize;
      write(fortranFieldSize);
    }

    //! Get a memory-mapped view of the file at the current write location, with the intention of writing n_elements
    template<typename DataType>
    auto getMemMap(size_t n_elements) {
      auto region = MemMapRegion<DataType>(fd,offset,n_elements);
      offset+=n_elements*sizeof(DataType);
      region.onFinish([this]() {
        // leave file position as though we just finished writing this in a "normal" way
        // this is important for the fortran file writing below. Note that although the
        // end of the fortran block could in principle be written before the memmap is
        // created, this non-sequential writing caused erratically bad performance with
        // network file systems
        ::lseek(this->fd, this->offset, SEEK_SET);
      });
      return region;
    }

    //! Get a memory-mapped view of the file for writing, and surround it with Fortran-style size blocks
    template<typename DataType>
    auto getMemMapFortran(size_t n_elements) {
      int fortranFieldSize = getFortranFieldSize(n_elements*sizeof(DataType));

      write(fortranFieldSize);
      auto region = getMemMap<DataType>(n_elements);
      region.onFinish([fortranFieldSize, this]() {
        this->write(fortranFieldSize);
      });

      return region;
    }

  };
}


#endif //IC_MEMMAP_HPP
