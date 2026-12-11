#ifndef VG_VARINT_HPP_INCLUDED
#define VG_VARINT_HPP_INCLUDED

#include <vector>
#include <utility>
#include <cstdint>
#include <limits>

/** \file varint.hpp
 * Methods for storing a vector of integers with variable bit width
 * Implements protobuf's varints
 */

namespace vg{
using namespace std;

    /* A struct to store a vector of integers with variable bit width
     * Values can only be accessed in order, and only added to the end of the vector
     */
    struct varint_vector_t {
    

        public:
    
        //The actual data stored in the vector
        //TODO :Should be private
        std::vector<uint8_t> data;

        //Add an integer value to the end of the varint vector
        void add_value(size_t value);

        //Add a byte directly (don't encode it)
        void add_one_byte (const uint8_t& byte) { data.emplace_back(byte);}
    
        //Get the integer at the given index. 
        //Index refers to the index in the vector of bytes, not the nth value stored in the vector
        //Also return the index of the next value
        //Returns std::numeric_limits<size_t>::max() as the next index if the current index is the 
        //last thing in the vector
        //It is defined here so that the many callers that read zipcodes
        //can inline it.
        inline std::pair<size_t, size_t> get_value_and_next_index(size_t index) const {
            if (index >= data.size()) {
                throw_past_end(index);
            }

            //Each byte holds 7 bits of the value, least significant first.
            //Its high bit is 1 if more bytes of the value follow.
            size_t value = 0;
            size_t chunk_count = 0;
            //TODO: Shouldn't have to check the size of the array because the last thing should have a 0 in front of it anyway
            while (index < (data.size()-1) && (data[index]>>USABLE_BITS) == 1) {
                value |= ((size_t) (data[index] & MAX_VALUE) << (USABLE_BITS*chunk_count));
                index++;
                chunk_count++;
            }
            //The byte at index is the last byte of the value.
            value |= ((size_t) (data[index] & MAX_VALUE) << (USABLE_BITS*chunk_count));
            index++;

            if (index == data.size()) {
                index = std::numeric_limits<size_t>::max();
            }
            return std::make_pair(value, index);
        }

        ///Equality operator
        inline bool operator== (const varint_vector_t& other ) const{
            return data == other.data;
        }
        size_t byte_count() const {
            return data.size();
        }
        
        /// Print bit representation for debugging.
        void print_self() const;

        /// Dump to a normal vector
        std::vector<size_t> to_vector() const;

        /// Load from a normal vector
        void from_vector(const std::vector<size_t>& values);

        
        private:

        //Throw the error for reading at an index past the end of the data.
        [[noreturn]] void throw_past_end(size_t index) const;

        const static size_t USABLE_BITS = 7;
        //01111111
        const static uint8_t MAX_VALUE = (1 << USABLE_BITS) - 1;


    
    };
}
#endif
