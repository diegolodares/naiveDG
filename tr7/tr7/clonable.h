#ifndef _TR7_CLONABLE_H_
#define _TR7_CLONABLE_H_


#include <memory>


#include "tr7/tr7types.h"


//
// Defines the "Clonable" class, which can be used to implement a cloning scheme
// using the CRTP (Curiously Recurring Template Pattern) for an abstract class,
// which must define a virtual const function clone().
//


namespace tr7
{
    template<class Base, class Child>
    class Clonable : public Base
    {
        //
        // Clonable class, used to implement a cloning scheme employing the CRTP. It enables obtaining
        // deep copies of "pointers-to-base" in an easy, non-invasive way. Example:
        //
        //     struct Pet
        //     {
        //         virtual std::string dothing() = 0;
        //         virtual std::unique_ptr<Pet> clone() const = 0; // MUST define this function
        //     };
        //
        //     struct Cat : public Clonable<Pet, Cat> { virtual std::string dothing() override { return "meow"; } };
        //     struct Dog : public Clonable<Pet, Dog> { virtual std::string dothing() override { return "woof"; } };
        //
        // And now we can make deep copies of pointers to Pet, calling clone() on the pointer, without the need to
        // implement a clone() member override in each derived class. Moreover, the class provides a get() function
        // that, when called on the pointer-to-base, will return a reference to the actual type.
        //

        static_assert(std::is_polymorphic<Base>::value, "tr7::Clonable: only polymorphic types are supported.");
        static_assert(has_clone<Base>::value, "tr7::Clonable: only Base types with a clone() member function that can be overriden are supported.");


    protected:

        using Base::Base;


    public:

        const Child& get() const
        {
            return static_cast<const Child &>(*this);
        }

        Child& get()
        {
            return const_cast<Child &>(static_cast<const Clonable *>(this)->get());
        }

        std::unique_ptr<Base> clone() const override final
        {
            // the traditional clone() method would be "return new Child{ get() };"
            return std::make_unique<Child>(get());
        }


    };


}


#endif